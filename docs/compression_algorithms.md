# PBGZ 技术文档：FASTQ / SAM / BAM 压缩算法

本文档基于当前仓库实现（PBGZ 2.2.0，当前优化版本 P40）整理，重点说明：

- 文件如何切块、如何分字段/分列；
- 每个字段如何选择压缩器、如何试压与回退；
- FASTQ、SAM、BAM 三条压缩/解压路径的具体算法；
- 各个编码器的原理、特点与适用场景；
- 常用参数与适用场景的选择建议。

相关源码位置见文末“源码索引”。

---

## 1. 总体架构

### 1.1 PBGZ 容器格式

PBGZ 文件由三部分组成：

1. **文件头**：`PBGZ` magic、3 字节版本号、扩展头；
2. **文件描述信息**：JSON 元数据（经 `coder_json` 压缩/编码），记录原始文件格式（SAM/BAM/FASTQ/BINARY）、参考信息、校验方式、文件级参数等；
3. **数据块**：多个相互独立的块，每块包含：

```
magic 0x000000DB | block_meta_len | block_meta(JSON) | data_len | data | data_checksum | origin_checksum
```

每个数据块都记录：

- 该块使用的字段/流元数据（每个 stream 的 `coder.magic`、`srclen`、`dstlen`、布局标记等）；
- 压缩数据块校验和；
- 原始数据校验和（默认 FarmHash128，兼容旧文件 MD5）。

因为每个块自带完整解码信息，所以支持：

- 多线程按块独立压缩/解压；
- 文件拼接（文件头/文件 meta + 后续数据块）；
- 随机读/按块定位；
- 部分块损坏时仍可跳过损坏块读取其他块（容器层能力）。

### 1.2 压缩流水线

```
reader 线程
  └─ 读取/解包输入 → 分块 → 记录块边界(npos) → 计算块 MD5/校验
       └─ 第一个数据块上运行 CodecSelector 文件级预选（一次；SAM/FASTQ 走 analyze，结构化 BAM 走 analyzeBam）
            └─ inputDataPool
worker 线程（-t 个）
  └─ 每个块独立创建 Actuator → preAnalysis → compress → outputDataPool
writer 线程
  └─ PbgzBlockWriter 顺序写块
```

要点：

- **文件级预选只做一次**：在第一个有数据的块上采样并给各字段选择 coder/布局，结果写入 `PreprocessInfo`，后续块共享。
- **块内压缩相互独立**：每个块有自己的字段表、CIGAR 解析表、QNAME 字典、QUAL 频率表等，块间不依赖。
- **参考基因组全局共享**：SAM/BAM 使用 2-bit squash + matched 标记；FASTQ GEN2 额外建立参考 hash 索引用于 read 定位。
- **解压按 meta 里的 coder magic 分派**：编码端每个 stream 独立写 `coder.meta`，解码端不依赖当前版本默认选择，旧文件可以继续解。
- **异常/无法结构化编码的块会降级为 BINARY**：例如 FASTQ/SAM 尾部不在记录边界、结构校验失败等，直接按通用二进制压缩，解码原样还原。

### 1.3 压缩级别（`-l`）与块大小

`-l` 控制块大小/内部 BWT 块大小和内存/速度权衡：

| 级别 | PBGZ I/O 块目标 | BWT_CM 内部块 |
|---|---|---|
| l1 | 256 KB | 1 MB |
| l2 | 512 KB | 4 MB |
| l3 | 1 MB | 8 MB |
| l4 | 2 MB | 16 MB |
| l5（默认） | 4 MB | 32 MB |
| l6 | 8 MB | 64 MB |
| l7 | 16 MB | 128 MB |
| l8 | 32 MB | 256 MB |
| l9 | 64 MB | 2 GB（极端压缩） |

> 注意：SAM/BAM 的**实际切块粒度**并不直接按字节，而是按 reads 数 + bases 上限（见 1.4），`-l` 主要影响 BWT/FC/QUAL 内部块和内存。

### 1.4 三种格式如何切块

#### FASTQ

- 输入按 `-l` 对应字节目标读取，按 **4 行一条记录** 对齐；块尾不完整记录缓存到下一块。
- 非法结构（不是 `@` 开头、SEQ 含非法碱基、`+` 行不合法、SEQ/QUAL 长度不一致等）整块降级为 `BINARY`。
- 按块内最大 read 长度分两代：
  - `max read length <= 2048`：`FASTQ_GEN2`，可使用参考基因组映射；
  - `max read length > 2048`：`FASTQ_GEN3`，不建参考映射（直接走无参考路径）。
- 一条记录拆成四列：`ID`、`SEQ`、`COMMENT`、`QUAL`。

#### SAM

- 文件头 `@...` 单独成块（`splitHeader`）。
- 数据块按 **reads 数** 切分，并限制 bases 总量（CRAM 规则）：
  - `readsPerBlock = reads * 500` 是 base 上限；
  - l1–l5：每块最多 10,000 reads；
  - l6–l7：每块最多 25,000 reads；
  - l8–l9：每块最多 100,000 reads；
  - 达到 reads 或 bases 上限任一即切块，单条 read 不跨块拆分。
- 每行按 `\t` 拆成 SAM 字段：QNAME、FLAG、RNAME、POS、MAPQ、CIGAR、RNEXT、PNEXT、TLEN、SEQ、QUAL、OPTION。

#### BAM

- 输入是 BGZF 压缩的 BAM；读取时先并行解 BGZF（`BamGzBlockReader` / BGZF 并行解码）。
- **文件头（SAM 文本形式）单独成块**；数据块按与 SAM 相同的 reads 数 + bases 上限切分。
- BAM 走**结构化列路径**：`BamBlockReader` 保存 `[u32 size][record]` 原始 BAM 记录流，`BamColumns` 解析成列（不物化整行 SAM 文本）：
  - 固定列：FLAG(u16)、REFID(i32)、POS(i32)、MAPQ(u8)、NEXT_REFID(i32)、NEXT_POS(i32)、TLEN(i32)；
  - 变长列：QNAME(字节流+长度)、CIGAR(op 列表+每记录 op 数)、SEQ(展开的 4-bit 碱基字符+长度)、QUAL(ASCII 质量字符)、TAGS(原始 aux 字节+长度)；
- 每个结构化块最终由 `BamCodecActuator` 按字段列压缩。

---

## 2. 压缩器选择框架

### 2.1 文件级预选（CodecSelector）

在第一个有数据的块入队前，reader 线程运行 `CodecSelector::analyze`（SAM/FASTQ）或 `CodecSelector::analyzeBam`（结构化 BAM）：

1. 从第一块采样最多 `4 MB` 原始字节（`SAMPLE_TARGET`）；SAM/FASTQ 按文本行解析；结构化 BAM 由 `analyzeBam` 直接从 `BamColumns` 构造等价的每字段样本和 `LineSample` 视图，不生成整条 SAM 文本样本（详见 [2.6 BAM 专用预选实现](#bam-preselect)）；
2. 将样本拆成各字段的字节流和一行的 `LineSample` 视图（行式 coder 使用）；
3. 对每个字段：
   - 字段样本 `< 64 KB`：标记 `SKIPPED`，直接用字段默认 coder；
   - 否则生成候选集合：
     `field_coder_config.h` 中该字段、该 `-l` 的候选列表 ∩ 已实现/允许试压的 coder；
   - 普通候选在 `256 KB` probe 上试压（`coder_bwt_cm` 按 probe 选择能容纳的 BWT 内部块级别）；
   - 行式 coder（`AFFIX_MATCH`）按采样行逐行喂入试压；
4. 所有字段试压并行执行（`runTrialsInParallel`）；
5. 记录每个字段的试压候选、大小、耗时，并选择胜者。

### 2.2 选择规则

- **只看压缩后大小**：`pickTrialWinner` 选最小 `trialLen`；
- 平局保留固定 `trialPriority` 顺序中的先试者（时间只用于日志/统计，不改变输出字节）；
- 只有一个候选时直接选中，不跑试压；
- 试压失败/样本不足 → 使用字段默认 coder，不阻塞整个文件；
- 预选本身失败 → 所有字段使用默认 coder。

候选按 `CoderFactory` 描述表中的 `trialPriority` 排序，典型优先级：

```
FC(10) < AFFIX_MATCH(20) < BWT_CM(30) < ARITH(40) < ARITH_K(41)
< ARITH_CTX(45) < QCM(60)
```

### 2.3 字段候选与默认 coder 总表

#### SAM

| 字段 | 候选 | 默认 fallback | 实际编码说明 |
|---|---|---|---|
| QNAME | `BWT_CM, FC` | `BWT_CM` | 实际走 affix/qname/dedup 专用布局 |
| FLAG | `BWT_CM, FC, AFFIX_MATCH` | `BWT_CM` | 定长 u16 数值流；AFFIX 胜出时走文本列 |
| RNAME | `BWT_CM, FC` | `BWT_CM` | 染色体索引 + 名称字典 |
| POS | `BWT_CM, ARITH` | `BWT_CM` | delta LEB128 数值流（按 RNAME 重置） |
| MAPQ | `BWT_CM, FC, AFFIX_MATCH` | `BWT_CM` | 定长 u8 数值流 / 文本列 |
| CIGAR | `BWT_CM, FC, AFFIX_MATCH` | `BWT_CM` | 文本 CIGAR 列 |
| RNEXT | `BWT_CM, FC` | `BWT_CM` | 染色体索引 + 名称字典 |
| PNEXT | `{}` | `BWT_CM` | 实际走 QNAME 配对重建 + 异常流 |
| TLEN | `{}` | `BWT_CM` | 实际走 POS/PNEXT/CIGAR 重建 + 异常流 |
| SEQ | `FC, ARITH_CTX`（l9 加 `BWT_CM`） | `FC` | 参考/共识/无参考三条路径，见 [5.13 SEQ 字段](#sam-seq) |
| QUAL | `QUAL, FCV2, QCM`（l9 加 `BWT_CM`） | `QUAL` | 记录级质量模型 + 频率表 |
| OPTION | `BWT_CM, FC, AFFIX_MATCH` | `BWT_CM` | per-tag 派生 / strip / plain |

#### BAM

BAM 有独立的字段配置表 `kBamFieldCoderConfig`（`bamFieldCandidates` / `bamFieldDefaultCoder` 等访问函数）；当前内容逐项与 SAM 表一致，但两者独立维护，后续可以分别调整。压缩 BAM 时，第一个结构化块由 `CodecSelector::analyzeBam` 直接读取 `BamColumns` 完成 BAM 专用预选，不再构造临时 SAM 文本样本；字段级试压语义与 SAM 对齐（QNAME-only 样本做三布局试压、POS 重建 delta varint、QUAL 记录级采样、SEQ 参考 payload 试压）。`BamCodecActuator` 按同一份 `PreprocessInfo.fields[0..11]` 的裁决，对 BAM 列应用专用的列变换与编码。因此 BAM 的“字段候选 / 默认 fallback”与上表相同，差异在于实际列编码：

| 字段 | 候选 / fallback（`kBamFieldCoderConfig`，当前同 SAM） | BAM 实际列编码 | 详细说明 |
|---|---|---|---|
| QNAME | `BWT_CM, FC` / `BWT_CM` | `\n` 分隔列；复用 affix/qname/dedup 三布局 | [6.3 QNAME](#bam-qname) |
| FLAG | `BWT_CM, FC, AFFIX_MATCH` / `BWT_CM` | u16 列或 dictionary + bitpack | [6.4 FLAG](#bam-flag) |
| RNAME | `BWT_CM, FC` / `BWT_CM` | reference id delta zigzag varint | [6.5 RNAME](#bam-rname) |
| POS | `BWT_CM, ARITH` / `BWT_CM` | 与 SAM 相同：delta LEB128 + POS prior | [6.6 POS](#bam-pos) |
| MAPQ | `BWT_CM, FC, AFFIX_MATCH` / `BWT_CM` | u8 列或 dictionary + bitpack | [6.7 MAPQ](#bam-mapq) |
| CIGAR | `BWT_CM, FC, AFFIX_MATCH` / `BWT_CM` | 由列还原文本 CIGAR，按文本列压缩 | [6.8 CIGAR](#bam-cigar) |
| RNEXT | `BWT_CM, FC` / `BWT_CM` | `varint-delta / diffexc / const` 三选一 | [6.9 RNEXT](#bam-rnext) |
| PNEXT | `{}` / `BWT_CM` | 与 SAM 相同：QNAME 配对重建 + 异常流 | [6.10 PNEXT](#bam-pnext) |
| TLEN | `{}` / `BWT_CM` | 与 SAM 相同：公式重建 + 约定投票 + 异常流 | [6.11 TLEN](#bam-tlen) |
| SEQ | `FC, ARITH_CTX`（l9 加 `BWT_CM`）/ `FC` | 列的参考 XOR / consensus / 无参考多流 | [6.12 SEQ](#bam-seq) |
| QUAL | `QUAL, FCV2, QCM`（l9 加 `BWT_CM`）/ `QUAL` | 记录级质量 coder + `qual_freq`/`qmiss` | [6.13 QUAL](#bam-qual) |
| TAGS | `BWT_CM, FC, AFFIX_MATCH` / `BWT_CM` | sequence 表 + typed/text + per-tag/combined/raw | [6.14 TAGS](#bam-tags) |

#### FASTQ

| 字段 | 候选 | 默认 fallback |
|---|---|---|
| ID | `BWT_CM, AFFIX_MATCH` | `BWT_CM` |
| SEQ | `FC` | `BWT_CM` |
| QUAL | `QUAL, FCV2, QCM` | `QUAL` |
| COMMENT | `BWT_CM, AFFIX_MATCH` | `BWT_CM` |

### 2.4 多块确认与文件级状态

因为有些字段首块样本只能代表文件前缀，reader 线程会在后续块上做确定性确认：

- **QNAME 布局确认**（SAM 用 `confirmQnameLayout`，结构化 BAM 用 `confirmBamQnameLayout`）：
  - 首块最多用 20,000 行试压 `affix / qname / dedup`；
  - 后续最多 4 个块，每块取 4,000 行累计比较；
  - 只有候选比当前小至少 `2%` 才切换布局；
  - 每个块在 dispatch 时快照自己的 QNAME 判定，晚切换不影响已入队块；
  - BAM 由 `confirmBamQnameLayout` 直接从原始 BAM 记录流提取 `lReadName + QNAME`，构造 QNAME-only 行样本后复用同一确认逻辑，渲染整条 SAM 记录不再参与。
- **QUAL coder 确认**（`confirmQualCoder`）：
  - 只针对 `QCM` 与 `QUAL` 两种 coder；
  - 后续块取中部约 2 MB 样本试压；
  - `QCM -> QUAL`（慢转快）：1 块有任何领先就切；
  - `QUAL -> QCM`（快转慢）：需要 2 块且累计小至少 2%；
  - 最多观察 4 块；块 meta 记录该块实际使用的 coder。
- **SEQ 参考匹配流 probe**：
  - 在真实块 payload 上比较 `FC / ARITH_CTX / ARITH_K`；
  - 按 block 1、8、32、128……的确定性顺序采样，避免线程调度影响文件字节；
  - 文件 >= 8GB（BAM 按 BGZF/BAM 体积与 SAM 文本体积换算）时使用更宽松的大文件阈值。
- **QUAL prior**（`coder_fcv2`）：
  - 仅当预选选中 `fcv2` 且估算全文件 QUAL 量值得时启用；
  - reader 跨块最多收集 45 MB QUAL 训练 prior；
  - 某块出现 prior 字母表外字符时，该块自动退回无 prior 的 fcv2。

### 2.5 BAM 的列路径特殊策略

- BAM 第一块由 `CodecSelector::analyzeBam` 直接基于 `BamColumns` 做字段预选，使用独立的 `kBamFieldCoderConfig`（当前与 SAM 表一致），不构造 SAM 文本样本；
- 结构化 BAM 块按 `BamColumns` 直接编码；后续块的 QNAME 布局确认由 `confirmBamQnameLayout` 直接从原始 BAM 记录流提取 QNAME 行完成，也不需要渲染整条 SAM 记录；详细采样与试压流程见 [2.6 BAM 专用预选实现](#bam-preselect)；
- **缺失 SEQ（`SEQ='*'`，`l_seq=0`）的块**有额外回退机制：
  - 前 4 个块（warm-up）在结构化列编码同时并发试算 raw-BAM 二进制候选；
  - 若原始二进制候选更小，文件级确定性 mode 可切换为 raw-binary 路径；
  - raw-binary 块使用 `BamRawBinaryCodecActuator`：先把 BAM 记录拆成定长字段转置、QNAME、CIGAR、SEQ、QUAL(+33)、AUX 等同类区段，再交给 FC/BWT 压缩，解压做无损逆变换（`bam_xform=splitq1`）。
- 非 warm-up 的缺失 SEQ 块也会按规则抽样比较 columns 与 raw-binary 大小；
- TAG 的 per-tag / combined / raw 布局在前 64 块内做确定性采样和收窄，避免线程并发导致布局随调度变化。

### 2.6 BAM 专用预选实现

<a id="bam-preselect"></a>

BAM 预选不再构造临时 SAM 文本样本，也不再走 SAM 文本 walker；`CodecSelector::analyzeBam` 直接消费 `BamColumns`，候选列表与默认 coder 来自独立的 `kBamFieldCoderConfig`（`eligibleBamCandidates` / `bamFieldCandidates` / `bamFieldExtremeCandidates`）。`CodecSelector::analyze` 遇到 `getBamColumns() != nullptr` 的块会自动分派到 `analyzeBam`。所有字段试压保持与旧渲染样本相同的决策语义，因此压缩输出字节不变。

1. **列解析**：若 `cols.columnsBuilt == false`，先对 `[u32 size][record]` 原始记录流执行 `bamcol::parseRecordStream`。
2. **样本边界**：`computeBamSampleInfo` 仅计算旧渲染样本会包含的记录前缀（容量 `2 * max(64 MB, rawBlockLen * 2 + 1 MB)`）及每条记录的字段行长；不分配也不拼接整条 SAM 文本。
3. **通用字段样本**：`BamFieldFormatter` 通过 `bam_field_format.h` 的 `cigarOpText` / `renderTags` 逐字段还原文本（QNAME、FLAG、RNAME、POS、MAPQ、CIGAR、RNEXT、PNEXT、TLEN、SEQ、QUAL 以及 tag 首字段），构造 `fieldBufs` 和行式 coder 的 `LineSample` 视图；沿用 4 MB 扫描预算、字段样本切分和 `line[0]=='@'` 跳过语义。
4. **QNAME**：`selectBamQnameLayout` 用 `name + '\t' + '\n'` 构造 QNAME-only 紧凑行样本，复用 `analyzeQnameColumn` 与 `encodeQnameSplit/ByQname/Dedup` 三布局试压；首块 `qnameInitialBlockId` 保持原语义（`UINT32_MAX`），后续块由 `confirmBamQnameLayout` 从原始记录流直接提取 QNAME 行（最多 20,000 条）再调用 `confirmQnameLayout`。
5. **POS**：`selectBamPosDeltaCoder` 直接由 `refId/pos` 重建与文本路径相同的 LEB128 delta varint、RNAME 变化重置和 byte histogram，共享 `finishPosDeltaSelection` 比较 `BWT_CM` 与 `ARITH`；BAM POS prior 生成阈值与 SAM 相同。
6. **QUAL**：`extractBamInitialQualSamples` 直接从 `cols->qual/seq/lSeq/flag` 生成记录级 `QualSampleRecord`，保持原渲染样本的扫描预算与 `QUAL_TRIAL_MAX` 预算语义；候选使用 BAM QUAL 行（l9 极端候选同样由 `bamFieldExtremeCandidates` 补充）；后续 `confirmQualCoder` 仍使用结构化列采样 `collectBamQualSamplesInto`。
7. **SEQ 参考试压**：`selectBamSeqReferenceCoder` 直接遍历列构造 2 MB SEQ 样本（`lSeq=0` 保持渲染文本 `*` 语义、RNAME 通过 @SQ 名称映射 `chrId`、CIGAR 生成文本后交共享 `parseCigarOps`），随后与 SAM 共用 `runSeqRefTrial` 完成 payload、98% 零 RLE、`m+ins` 布局、match coder 与 `nposForm` 决策（`nposForm` 使用 BAM 配置）。
8. **字段编码阶段**：`BamCodecActuator` 使用 `bamFieldDefaultCoder` / `makeBamFieldEncoder` / `CoderFactory::makeBamProfileEncoder` / `bamFieldCoderForMode` 读取 BAM 配置，`CoderFactory::supportsAffix` 对 BAM 也查 `bamFieldCandidate`；块编码仍完全基于 `BamColumns`，解码端不变。

---

## 3. 通用编码器原理与适用场景

### 3.1 `coder_bwt_cm`

- **原理**：对输入做 BWT（`libsais`），BWT 输出逐字节进入自适应二元上下文模型 + 区间编码；块头记录长度、BWT 主索引等。
- **模式**：支持行式和整块；支持 `-l` 选择内部 BWT 块大小（见 1.3）。
- **特点**：通用主力，压缩率高、稳定；`minLevel=8` 只是“l8 起才作为试压候选”，l1–l7 仍可作为默认/回退 coder 使用。
- **适用**：SAM/FASTQ 文本列（QNAME、RNAME、CIGAR、OPTION、ID、COMMENT、SEQ 无参考行式、异常流等）。

### 3.2 `coder_fc`

- **原理**：LZP 预处理（hash size 17、min match 28）→ BWT → 上下文区间编码；整块处理。
- **限制**：只支持整块（非行式），输入必须满足 `32 < len < FC_MAX_LEN`（约 2GB）；太小/太大自动退回 `BWT_CM` 或由调用者换 coder。
- **特点**：通常在长列、重复结构丰富的数据上压缩率最高，是 SEQ 无参考 / OPTION typed / FASTQ SEQ 的强候选。
- **适用**：整列拼接的 SEQ、长的 typed OPTION/TAG 值流、FASTQ 无参考 SEQ 等。

### 3.3 `coder_affix_match`

- **原理**：行式前后缀匹配：每条新行与上一行比较公共前缀/后缀，只编码变化中段；中段使用 8192 个 `SIMPLE_MODEL<128>` 上下文模型之一（按上下文选择），带长度模型。
- **特点**：对名称/短字段中大量重复前缀或后缀非常有效；必须逐行喂入，不能整块喂。
- **适用**：QNAME/ID 分段、FLAG/MAPQ/CIGAR 文本列、COMMENT 等。

### 3.4 `coder_arith`

- **原理**：order-0 自适应算术编码（当前为 htscodecs 风格 carry-less range coder；旧 legacy 解码兼容），可按 256×uint16 的 512 字节 prior 初始化概率。
- **特点**：对低熵、短/离散整数流效果好，可作为 POS delta varint 的候选；如果全文件 POS varint 预估 >= 100KB 且 arith 胜出，会在文件 meta 写 512B POS prior。
- **适用**：POS delta varint 等数值/小字母表流。

### 3.5 `coder_arith_k`

- **原理**：htscodecs 风格 order-1 rANS 字节编码；可选碱基 4-base 打包，`aknopack` 可关闭打包。
- **特点**：速度快、对短读全 ACGT 的 SEQ 匹配流友好；整块解码。
- **适用**：SAM/BAM SEQ 的 match/raw 流候选。

### 3.6 `coder_arith_ctx`

- **原理**：与 `arith_k` 同一实现但使用 order-2 + 算术编码，magic 为 `coder_arith_ctx`；整块。
- **特点**：当 order-2 上下文明显更小且仍可接受速度时替代 order-1。
- **适用**：SEQ 匹配流候选（l5+）。

### 3.7 `coder_rans`

- **原理**：静态频率模型 rANS；当前实现会在块内尝试 order-0 rANS / sparse order-1 rANS / raw，取最短者并写 flags。
- **特点**：近似 O(1)/符号、解码快、块头自描述，不可压缩时退化为 raw。
- **适用**：用于需要快速熵编码的内部子流（如 SEQ split 的 `ins` 流）。

### 3.8 质量专用 coder

#### `coder_qual`

- **原理**：记录级质量模型，质量值量化后基于当前碱基类型（A/C/G/T/N）、上下文位置/前值、质量统计（GEN2 还带 SSE 上下文等）建模，算术/区间编码。
- **特点**：SAM/FASTQ 默认 QUAL coder；需要同一记录的 SEQ 作为上下文，需要按记录喂入。
- **适用**：各类 QUAL，尤其默认/长读兼容性好。

#### `coder_fcv2`

- **原理**：5 个不同粒度/类型的概率模型（cycle、previous value、base、strand、全局等）在 log-odds 域混合，二元区间编码；记录级；可带训练 prior；参数 tier（cycleMax/cycleBucket/prevShift/useDedup/counterMode）随流头记录。
- **特点**：短读 QUAL 常胜；支持跨块 prior 训练（最多 45MB）；平均读长 >= 500bp 或质量字母表 > 64（`FCV2_TREE_CAP`）时会被排除。
- **适用**：短读、质量分布稳定的 FASTQ/SAM/BAM QUAL。

#### `coder_qcm`

- **原理**：质量值 order-2 上下文模型：全局 + 前一值 + 前二值三个阶，插值 PPM 平滑，bit tree + range coder；块头写排序后的 alphabet；alphabet >128 时关闭 order2。
- **特点**：普通字节流 coder，但只列在 QUAL 候选表；长读/大 alphabet 场景可能胜过 `qual`。
- **适用**：QUAL 候选，尤其是长读、质量分布复杂的数据。

### 3.9 QNAME 专用 coder

#### `coder_qname`

- **原理**：整列跨行去重：4096 行环形缓冲 + direct-mapped hash table；命中写 1 bit flag + 距离；未命中按行长和每个位置的自适应模型编码；输入每条名字含行尾分隔符。
- **特点**：适合 QNAME 大量重复或短周期复用的数据；整列一个流。

#### `coder_qname_dedup`

- **原理**：配合 affix 首现流使用：每块写 `lines` 个 flag 字节（0 首次/1 重复）+ 三个 24-bit 小端距离平面；flag/各平面分别用自适应模型，重复约 10 bit/条。
- **特点**：块内字典，块间独立；适合大量配对 reads 之后重复 QNAME 或重复查询名的数据。

### 3.10 辅助 coder

| coder | 用途 |
|---|---|
| `coder_ppmd` | 参考基因组 squash 分块压缩进 PBGZ（参考打包路径，16MB/块） |
| `coder_json` | 文件/块 meta JSON 的专用编码 |
| `coder_affix_match` / `coder_bwt_cm` / `coder_rans` | 各字段/异常流/字典流以及 `ins` 子流使用的底层 coder |

---

## 4. FASTQ 压缩算法

### 4.1 总体分列

一条 FASTQ 记录固定 4 行：

```
@ID
SEQ
+COMMENT
QUAL
```

压缩时按四列处理：`ID`、`SEQ`、`COMMENT`、`QUAL`。每块按 4 行对齐，块内记录数由 `-l` 字节目标决定。

### 4.2 ID 列

1. **结构分析**（`preAnalysisIdFirstLine` / `preAnalysisId`）：
   - 从第一行 ID 开始，在默认分隔符集合 `/ : = space _ . , - # \r \t \n` 中记录出现的分隔符及位置；
   - 要求后续记录的 ID 具有相同分隔符顺序且每段非空，否则退化为整列模式；
2. **split 模式**（`compressIdInSplit`）：
   - 按分隔符切段，每段独立一条子流；
   - 对“长度不固定且全数字”的段：用 `BWT_CM`（行式）；
   - 其他段（固定长度或非全数字）：用 `AFFIX_MATCH` 行式；
   - 每段写一条 `streams[]` 元数据；
3. **整列模式**（`compressIdInAll`）：
   - 整个 ID 行（含行尾）作为一条列流，按字段配置选择 `BWT_CM` 或 `AFFIX_MATCH`（行式）。
4. ID 不单独记录行数，依赖块内 4 行对齐和 npos 还原。

<a id="fastq-seq"></a>

### 4.3 SEQ 列

FASTQ 根据块类型分两条路径。

#### A. `FASTQ_GEN2` 且提供参考（`compressBaseWithRef`）

适用于最大 read 长度 `<= 2048` 且调用方给了参考，并且参考索引可用。

1. **参考索引**：
   - `makeIndex()` 将参考 squash 按 31bp 的 group、step 32 建立 hash 索引（`CityHash64`，约 32M 桶）；
   - 每条 read 尝试正/反链和 4 种 alignment offset；
   - 允许最多 2 个 mismatch（`MAPPED_THRESHOLD_GEN2=2`）。
2. **逐 read 处理**：
   - 去掉 `N` 后若仍有非 ACGT 字符（小写/IUPAC 等）：该 read 直接写原始字符（literal，`mdir=2`）；
   - read 长度 <= `baseGroupLen + 4`：不走参考，用 2-bit 编码或 literal；
   - 能匹配参考：生成与参考 2-bit 比较的异或差异字节流（match payload）；
   - 不能匹配/未命中：写自身 2-bit 或 literal ASCII，`mpos=0`、`mpair=2`。
3. **子流布局**（`meta["base"]["streams"]`）：
   - `m`：匹配差异流；如果整块 >=98% 字节为零（`splitSeqMatchStream`），执行 RLE split：
     - `m`：零 run 长度；
     - `mval`：非零差异值；
   - `mpos`：每条 read 在参考上的位置；比较 delta zigzag varint 与绝对 uint64，取较小的一种，meta 标记 `delta/count`；coder 在 FC 窗口内用 `FC`，否则 `BWT_CM`；
   - `mpair`：方向/命中标记流（正/反/未命中/literal 等），在 FC 窗口内用 `FC`，否则 `BWT_CM`；
   - `npos`（有 N 时）：N 在拼接序列中的位置，三种形式取最小：
     - `nposd`：前向 varint delta；
     - `nposr`：gap + run length；
     - `npos`：绝对 uint32；
     - coder 用 `BWT_CM`；
   - `baselen`（读数长度不固定时）：每 read 长度相对最短长度的 varint，`BWT_CM`；
   - `> 5` 个流时还包括 `selfref` 等扩展（FASTQ 参考路径当前主要是上述流）。
4. **编码 coder**：
   - `m`/`mval`/`npos`/`baselen` 用 `BWT_CM`；
   - `mpos`/`mpair` 优先 `FC`（长度窗口内），否则 `BWT_CM`；
   - 元数据记录 `minlen/maxlen/ncount/litbases` 以及每条子流的 coder magic，解压端按 magic 还原。

#### B. 无参考 / `FASTQ_GEN3`（`compressBaseWithoutRef`）

- 不走参考映射，直接把所有 read 的 SEQ 拼成整列；
- 若 read 长度不一致，在每行末尾保留/加入 `\n` 作为分隔（`addLength=1`），使解码端能按行切回；长度固定时不需要分隔符；
- coder 选择：
  - `FQ_SEQ` 字段候选 `FC`，fallback `BWT_CM`；
  - 若选到 `FC` 且 `32 < baseSrcLength < FC_MAX_LEN`：整列整块交给 `FC`；
  - 否则（`FC` 不可用或长度不合适）走行式 `BWT_CM`；
- 元数据记录 `minlen/maxlen/coder/totalsrclen/totaldstlen`。

### 4.4 COMMENT 列

`preAnalysisComment` 将 COMMENT 归为三类：

| 类型 | 处理 |
|---|---|
| `PLUS_ONLY` | 只有 `+`，不写 COMMENT 流 |
| `SAME_AS_ID` | COMMENT 与 ID 相同（或仅 `+ID`），解码时复制 ID，不写流 |
| `OTHER` | 其他注释，整列（每行含换行）按 `FQ_COMMENT` 字段配置压缩（候选 `BWT_CM`/`AFFIX_MATCH`） |

### 4.5 QUAL 列

- 与 SAM QUAL 共用记录级质量压缩路径：
  - 候选：`coder_qual` / `coder_fcv2` / `coder_qcm`（l9 可加 `BWT_CM`）；
  - 每条记录以对应 `SEQ` 作为 base 上下文，strand 恒为 forward（无 FLAG 反转信息）；
  - 逐记录喂给 `qual_record_encoder`；
- 每条 QUAL 流后面附一条 `qualityfreq` 频率表流（`BWT_CM` 压缩），用于解码端重建质量模型/频率信息；
- `fcv2` 被选中时按 2.4 的规则训练 prior 并写入辅助块；块内出现 prior 字母表外质量值时本块退回无 prior fcv2；
- 解压按块 meta 中的 `qual` 流 coder magic 和频率表重建 `qual_record_decoder`，按每条 QUAL 长度逐条解码。

### 4.6 FASTQ 压缩流程小结

```
FASTQ 块
 ├─ ID      : 分隔符分析 → 分段行式(BWT_CM/数字段, AFFIX_MATCH/其他段) 或整列 BWT_CM
 ├─ SEQ     : GEN2+参考 → 映射+XOR 2bit + RLE/位置/方向/N/长度子流
 │            GEN3/无参考 → 整列 FC（窗口内）或行式 BWT_CM
 ├─ COMMENT : plusonly/sameasid 不写流；other 整列压缩
 └─ QUAL    : 记录级 QUAL/FCV2/QCM + qualityfreq 流
```

---

## 5. SAM 压缩算法

<a id="sam-compression"></a>

### 5.1 分列与块结构

- 文件头 `@...` 单独成块（`splitHeader`）。
- 数据块按 **reads 数** 切分，并限制 bases 总量（CRAM 规则）：
  - `readsPerBlock = reads * 500` 是 base 上限；
  - l1–l5：每块最多 10,000 reads；
  - l6–l7：每块最多 25,000 reads；
  - l8–l9：每块最多 100,000 reads；
  - 达到 reads 或 bases 上限任一即切块，单条 read 不跨块拆分。
- 每行按 `\t` 拆成 SAM 字段：QNAME、FLAG、RNAME、POS、MAPQ、CIGAR、RNEXT、PNEXT、TLEN、SEQ、QUAL、OPTION。
- `preAnalysis()`：
  - 解析 header 中的 `@SQ` 等建立 `SamInfo` 染色体表；
  - 逐行 `scanDataLine` 记录每行 tab 位置（`contentPos`）、最大字段数、SEQ 长度/N 计数、QUAL 频率、CIGAR span 检查等轻量信息；
  - 块内维护 `mappedFlag/mappedChr/mappedPos/nextMappedChr/nextMappedPos/cigarReadLen`、`cigarOpList`、`baseLengthBuffer` 等共享表，供后续字段复用。
- 解压端按 meta 中的 `streams[]`（每个字段/子流的 `mode`、`srclen`、`dstlen`、`coder.magic` 等）逐字段重建行。

### 5.2 字段总览

| 字段 | 候选/默认 coder | 核心处理 | 详细说明 |
|---|---|---|---|
| QNAME | 实际走专用布局；候选 `BWT_CM, FC`，fallback `BWT_CM` | 三布局：affix 分段 / `coder_qname` / dedup | [5.4 QNAME 字段](#sam-qname) |
| FLAG | `BWT_CM, FC, AFFIX_MATCH`，fallback `BWT_CM` | u16 数值列或文本列 | [5.5 FLAG 字段](#sam-flag) |
| RNAME | `BWT_CM, FC`，fallback `BWT_CM` | 染色体索引流 + 名称字典 | [5.6 RNAME 字段](#sam-rname) |
| POS | `BWT_CM, ARITH`，fallback `BWT_CM` | delta LEB128 + POS prior | [5.7 POS 字段](#sam-pos) |
| MAPQ | `BWT_CM, FC, AFFIX_MATCH`，fallback `BWT_CM` | u8 数值列或文本列 | [5.8 MAPQ 字段](#sam-mapq) |
| CIGAR | `BWT_CM, FC, AFFIX_MATCH`，fallback `BWT_CM` | 文本 CIGAR 列 | [5.9 CIGAR 字段](#sam-cigar) |
| RNEXT | `BWT_CM, FC`，fallback `BWT_CM` | 染色体索引流 + 名称字典 | [5.10 RNEXT 字段](#sam-rnext) |
| PNEXT | 无通用候选，fallback `BWT_CM` | QNAME 配对重建 + 异常流 | [5.11 PNEXT 字段](#sam-pnext) |
| TLEN | 无通用候选，fallback `BWT_CM` | POS/PNEXT/CIGAR 重建 + 异常流 | [5.12 TLEN 字段](#sam-tlen) |
| SEQ | `FC, ARITH_CTX`（l9 加 `BWT_CM`），fallback `FC` | 参考 diff / 块内共识 / 无参考多流 | [5.13 SEQ 字段](#sam-seq) |
| QUAL | `QUAL, FCV2, QCM`（l9 加 `BWT_CM`），fallback `QUAL` | 记录级质量模型 + 频率表 | [5.14 QUAL 字段](#sam-qual) |
| OPTION | `BWT_CM, FC, AFFIX_MATCH`，fallback `BWT_CM` | tag_split / strip / plain | [5.15 OPTION 字段](#sam-option) |

---

### 5.3 公共编码原语

<a id="common-primitives"></a>

SAM、BAM 以及部分 FASTQ 字段共用以下编码原语；BAM 字段处理中如描述为“同 SAM”即沿用本节定义。

#### 变长整数（LEB128 varint）

- **无符号 varint** `putUvarint/readVarint`：每字节低 7 位存数据、最高位表示是否继续；小值占 1 字节。
- **有符号 zigzag varint**：`zz = (v << 1) ^ (v >> 63)`（实现为负数 `~v<<1 | 1`），把正负小整数映射到小的无符号值，再走 uvarint。
- **delta varint**：先算相邻值差，再 zigzag + varint；用于 POS、RNAME/RNEXT、QNAME 数字段、OPTION 数值列、异常行号等等。

#### 不存储、按规则重建（派生/推断）

| 字段/数据 | 不存什么 | 压缩端如何做 | 解压端如何恢复 |
|---|---|---|---|
| **PNEXT** | 正常配对的 mate 位置不直接存 | 按 QNAME 在块内配对，mate 的 POS 即本记录 PNEXT；不满足条件才写异常 | 先解 QNAME/POS，按相同 QNAME 分组反推 mate POS，异常覆盖 |
| **TLEN** | 正常配对的模板长度不存 | 由 POS/PNEXT/CIGAR span + mate span 按公式重建，逐块投票 bwa(`-1`) / minimap2(不 `-1`) 约定；仅异常写实际值 | 先预解 POS/CIGAR/PNEXT，重建 TLEN，再用异常流覆盖 |
| **OPTION 的 MD/NM** | 可重算的 MD/NM 文本不存 | 有可用参考 + CIGAR + SEQ 时按 CRAM 风格重算；可重算记录写 flag=0 | 解压时用参考+CIGAR+SEQ 重算；flag=1 的记录读异常值 |
| **SEQ** | 匹配参考/consensus 的碱基不完整存 | 只存与参考/块内 consensus 的 2-bit 异或差分流；全零 run 可用 RLE | 用参考/块内 consensus + 差分恢复原碱基 |
| **OPTION 序列前缀** | 每条记录的 `TAG:TYPE:` 前缀不逐条存 | 提取 sequence 表进 meta，记录只写 sequence 编号 | 按 sequence 编号查表重建每条 OPTION 文本 |

#### 条件不写流

- SAM TLEN **全 0 块**：不写 TLEN 流。
- PNEXT **全部可配对**：异常流不写（`exceptions=0` 或 `exc_enc=none`）。
- RNEXT **全相同**：`mode=const` 只在 meta 存一个值。
- FASTQ COMMENT 只有 `+` 或等于 ID：不写 COMMENT 流。
- 无法结构化编码的块退化为 `BINARY`，原样保存。

#### 小表/位图/异常流

- **BAM FLAG/MAPQ**：`dictionary + bitpack`：first-seen 值表，每记录映射为表索引，按 `ceil(log2(表项数))` 位紧缩打包；表项数与位宽写 meta。
- **QUAL qmiss**：按记录 bit 位图，1 表示 QUAL 是真正的缺失 `*`；只有需要区分的块才写（见 [SAM QUAL 字段](#sam-qual)）。
- **QNAME dedup / const**：flag 位图或常量文本。
- **异常记录**：通常按“位置升序”收集，存**相邻异常位置差值**而不是绝对行号；异常值可用 signed delta/zigzag varint；所有异常值相同（如 PNEXT 固定 mates 偏移）时把常量移到 meta。
- **SEQ/匹配流 RLE**：块内 ≥98% 字节为 0 时拆成：
  - `m`：零 run 长度，每个 run 用 uvarint；
  - `mval`：非零字节按出现顺序一人一个字节；
  - 解码按 run 展开并填入 `mval`。

---

### 5.4 QNAME 字段

<a id="sam-qname"></a>

QNAME 是字符串列，通常具有强结构（仪器名、flowcell、lane、tile、x/y 坐标、read 号等）。文件级在三种布局中取最优：

```
layout 0: 整列 coder_qname（跨行去重 + 位置模型）
layout 1: affix 分段拆分（qname_split）
layout 2: dedup（首次出现走 affix 分段，重复只写 flag + 距离）
```

#### 布局 1：affix 分段拆分（`encodeQnameSplit`）

1. **分隔符分析**：
   - 默认分隔符集合：`/ : = 空格 _ . , - # \r \t \n`；
   - 记录分隔符顺序和位置；后续每行必须按同样顺序找到这些分隔符，否则该块不可用 split；
   - 混合多种命名格式时，`analyzeQnameColumn` 用“分隔符最少的那一行”作为切分骨架（其余行必须可对齐），否则不可分。
2. **数字尾部合成切分**：
   - 对无真实分隔符、形如 `固定前缀 + 固定宽度数字尾部` 的名字（如 BGI/MGI 的 `E150029393L1C001R00100001875`），若尾部数字 run 长度 ≥4 且各行前缀/宽度一致，在数字前插入**合成切分符号 `0x01`**；
   - 该合成段不携带分隔符字节。
3. **分段后每段独立选择子布局**（取压缩后最小者）：

   | 子布局 `mode` | 适用条件 | 编码方式 | meta 关键字段 |
   |---|---|---|---|
   | `text`（无 mode） | 通用回退 | 段文本逐行喂 `coder_affix_match` | `coder` |
   | `const` | 所有行该段完全相同 | 常量文本只存一份，原始字节直写（无 coder） | `coder.magic=const` |
   | `numeric` | 全数字段 | 每行整数相对前值做 zigzag delta，再 varint，交 `BWT_CM`；前导零且宽度统一时记 `padw` | `padw` |
   | `cnt` | 全数字段；顺序相关性明显 | 与 `numeric` 相同的 delta，用 `id_int::Counter` 范围编码（小步长模型 + 宽步长树 + low bits） | `intw`、`intk`、`numv`、`padw` |
   | `intd` | 全数字段；scattered 值 | `id_int::Model`：高位自适应树 + 低位 raw bits | `intw`、`intk`、`padw` |
   | `intu` | 全数字段；范围较小且均匀 | 无模型范围编码：`[min,max]` 内均匀编码，`intb=min`、`intn=range` | `intb`、`intn`、`padw` |
   | `dict` | 段只有 ≤16 种不同文本（`kMaxDictEntries=16`） | 字典：`varint 项数 + 每项 varint 长度 + 文本`；行索引用 `id_int::Counter` 对**索引 delta** 编码 | `intw/intk/numv`，`coder.magic=int_field` |
   | `hexd` | payload 字母表 ≤32 字符、长度 ≤64、非纯数字 | `RangeCoder` 均匀编码：先编码长度相对 `minLen` 的偏移（若变长），再逐字符编码字母表下标 | `hexa`、`hexn`/`hexm` |

   细节：

   - **全数字判定**：payload 字符全为 `0-9`；有前导零时只有所有行宽度相同才允许数值化，解码用 `padw` 补回，否则退回 `text`；
   - **delta 数值 probe**：`numeric/cnt` 先对前 4096 个值做低成本 varint probe，只有估算比当前胜者小约 2% 才做完整 `BWT_CM`/`Counter` 编码；
   - **Counter/Model 位宽**：`id_int` 按最大步长/最大值算 `width` 和 `lowBits`，高位进自适应模型，低位直接输出；
   - **`dict`**：每行索引做 `index - prevIndex` 的 zigzag delta，再用 `Counter`；适合 lane/tile/read号/固定机器字段；
   - **段元数据**：`splitsym` 保存切分符号序列（启用合成数字切分时第一个为 `0x01`）；`streams[]` 每项有 `splitidx`、`mode`、`srclen/dstlen/coder`；首段包含起始字符与第一个分隔符；
   - 各段按 `splitsym` 顺序解码并拼回完整 QNAME。

#### 布局 0：整列 `coder_qname`（`encodeQnameByQname`）

- 整个 QNAME 列送入单个 `coder_qname` 流；
- `coder_qname` 内部跨行去重：
  - 4096 行环形缓冲（`RING_SIZE`）+ direct-mapped hash 表；
  - 与最近 4096 行内某行完全相同时，输出 1 bit 命中标记 + 距离（自适应模型）；
  - 未命中按行长 + 每个位置一个 `SIMPLE_MODEL<256>` 编码名字字符；
- 适合名字重复或格式变化不规律的数据。

#### 布局 2：dedup 布局（`encodeQnameDedup`，`qnameDedup=2`）

- **块内去重**：
  1. `unordered_map<string_view, uint32_t> last` 记录名字最近出现记录号；
  2. 首次出现：`keep[contentId]=1`，flag=0，进入首现名字流；
  3. 再次出现：flag=1，`distance = rec - last[rec]`，更新 last；距离写 3 个 8-bit 平面（24-bit little-endian，plane by plane）；
- **首现名字流**：复用 `encodeQnameSplit`，只对 `lineKeep` 标记的首现行编码（`newnames`）；
- **重复流**：`coder_qname_dedup`：
  - `lines` 个 flag 字节（`SIMPLE_MODEL<2>`）；
  - 三个距离平面分别用 `SIMPLE_MODEL<256>`；
  - `lines/reps` 放流头，重复一次约 10 bit；
- 解码先解 `dup` 得 flag/距离，再从 `newnames` 逐个取首现名字重建每个 QNAME。

#### SAM QNAME 布局选择与确认

- **首块试压**：第一块前 `20,000` 行同时试 `affix split / coder_qname / dedup`，取最小，写 `qnameUseAffix`（0/1/2）；
- **后续块确认** `confirmQnameLayout`：
  - 最多观察后续 4 个块，每块取前 4,000 行累计；
  - 只有替代布局比当前小至少 `2%`（`QNAME_SWITCH_MARGIN`）才切换；
  - reader 在块 dispatch 前快照 `qnameVerdictSnapshot`，每块按快照编码，保证乱序完成不影响字节；
- **BAM**：`selectBamQnameLayout` 从 `BamColumns` 构造 QNAME-only 紧凑行样本做相同三布局试压；`confirmBamQnameLayout` 从原始记录流提取 QNAME 行做后续确认；结构化列输入和混合格式分块差异见 [BAM QNAME 字段](#bam-qname)。

---

### 5.5 FLAG 字段

<a id="sam-flag"></a>

- 默认数值列：
  - 每行解析为 `uint16_t`，按 2 字节小端连续存为 `FLAG` 数值流；
  - 交该字段选定 coder（候选 `BWT_CM/FC`，fallback `BWT_CM`）。
- 如果预选阶段 `AFFIX_MATCH` 胜出（常见于列文本格式/异常文件），走普通文本列：把每行字段（含分隔符）逐行喂 `coder_affix_match`；
- 解码端根据 `streams[1].mode` 是否为 `"string"` 区分数值列和文本列；
- BAM 在 u16 列基础上额外做 dictionary + bitpack 候选，见 [BAM FLAG 字段](#bam-flag)。

---

### 5.6 RNAME 字段

<a id="sam-rname"></a>

- 用 `SamInfo` 的 @SQ 名称表，每行 RNAME 转成染色体索引（`0xFFFF` 表示 `*`，`0xFFFE` 表示 `=`/特殊值）；
- 写两条流：
  1. 索引流：每行染色体索引；
  2. 名称字典/名称流：@SQ 名称表对应的名称字符串；
- coder：按 RNAME 字段预选（`BWT_CM, FC`，fallback `BWT_CM`）；
- 解码按 @SQ 表把索引还原为 RNAME 文本；BAM 使用 reference id 的 delta varint，见 [BAM RNAME 字段](#bam-rname)。

---

### 5.7 POS 字段

<a id="sam-pos"></a>

- **delta LEB128**：
  - SAM POS 为 1-based；
  - 按行计算 `delta = pos - prevPos`；
  - 当 RNAME（染色体的 `mappedChr`）变化时，`prevPos` 和基线**重置为 0**；
  - `delta` 作为无符号 LEB128 varint 写流（按 64 位模还原）；
- **coder 选择**：
  - `selectPosDeltaCoder` 不试原始文本，而是重建 delta-varint 流后比较 `BWT_CM` 与 `ARITH`（至少 8KB varint 样本才试）；
  - 若 `ARITH` 胜出且估算全文件 varint 长度 >=100KB，生成 512B **POS prior**：
    - 256 个 LE uint16 权重，总权重约 2^14，写进文件 meta；
    - `coder_arith::set_prior` 用它初始化 order-0 概率模型；
- **元数据**：`mode="pos_delta"`，`srclen` 为 varint 字节数，`POSDEC` 日志记录 coder 与 prior 长度；
- **解码**：读取 varint，`posDeltaPrev += delta`，RNAME 变化时清零，输出 1-based POS；
- **BAM**：`selectBamPosDeltaCoder` 直接从 `BamColumns` 的 `refId/pos` 重建相同的 delta varint 与 histogram，共享 `finishPosDeltaSelection` 比较 `BWT_CM`/`ARITH`；差异见 [BAM POS 字段](#bam-pos)。

---

### 5.8 MAPQ 字段

<a id="sam-mapq"></a>

- 默认数值列：每行 `uint8_t`，1 字节/行，交字段 coder（候选 `BWT_CM/FC`，fallback `BWT_CM`）；
- 若 `AFFIX_MATCH` 胜出，则走文本列：每行字段（含分隔符）逐行喂 `coder_affix_match`；
- 解码依据 `streams[4].mode` 区分 `"string"` 与数值流；
- BAM 在 u8 列基础上额外做 dictionary + bitpack 候选，见 [BAM MAPQ 字段](#bam-mapq)。

---

### 5.9 CIGAR 字段

<a id="sam-cigar"></a>

- 每行取 CIGAR 字段（含 tab）按文本列逐行编码；coder 候选 `BWT_CM / FC / AFFIX_MATCH`（行式时 FC 自动退到 `BWT_CM`）；
- 解析时同时计算并缓存：
  - `baseLengthBuffer`：CIGAR 消耗 read 的长度（M/I/S/=/X 之和；`*` 为 0）；
  - `cigarReadLen`：CIGAR 消耗 reference 的长度（M/D/N/=/X 之和），供 TLEN 重建；
  - `cigarOpList[contentIdx]`：解析后的 op 列表，供 SEQ 参考跳转、N 处理等；
- 解码按文本还原 CIGAR，并重建上述 span/op 表；
- BAM 从列还原 CIGAR 文本后使用同一文本列编码算法，见 [BAM CIGAR 字段](#bam-cigar)。

---

### 5.10 RNEXT 字段

<a id="sam-rnext"></a>

- 与 [RNAME 字段](#sam-rname) 相同：染色体索引流 + 名称字典流；`=` 在解码时可写成与 RNAME 相同的简写；
- 字段候选 `BWT_CM, FC`，fallback `BWT_CM`；
- BAM 的 RNEXT 不使用索引+字典，而是比较 `varint-delta / diffexc / const`，见 [BAM RNEXT 字段](#bam-rnext)。

---

### 5.11 PNEXT 字段

<a id="sam-pnext"></a>

**核心思想**：双端测序中，一条记录的 PNEXT 通常就是同 QNAME 的 mate 的 POS，无需显式存储。

#### 编码步骤（SAM/BAM 共用逻辑）

1. **配对资格**：
   - 仅 `FLAG & 0x1`（paired）且 `(FLAG & 0x8)==0`（mate mapped）的记录参与有效配对；
   - 按 QNAME 分组，只关心 `count == 2` 的组。
2. **可重建判定**：
   - 组内有两条记录 r、mate；
   - 两条都满足配对资格，`nextPos[mate] == pos[r]` 且 `nextPos[r] == pos[mate]`；
   - 满足则 `rebuildable=true`，不写 PNEXT。
3. **异常值收集**：
   - 不能重建但 `validPair` 或有 `hasPnext` 的记录：
     - `hasPnext`：`delta = nextPos - pos`；
     - 否则（无 mate）：`delta = -1 - pos`（BAM 用 `-1` 表示无 mate，SAM 文本为 0/`*`）；
   - 记录异常记录序号 `idx` 与 `delta`。
4. **异常流压缩**：
   - 第一个流：记录序号 `idx - prevIndex` 的 uvarint（差分位置）；
   - 若所有异常 `delta` 相同：常量移到 meta（`exc_delta = zigzag64(firstDelta)`），流里不写 delta 值；
   - 否则每异常写 delta 的 zigzag varint；
   - 整个异常 blob 交 `BWT_CM`；
   - 元数据：
     - SAM：`mode="pnext_qname_rebuild"`，`exc_enc="varint2"/"none"`，子流名 `pnextexc`；
     - BAM：`mode="pnext_qname_rebuild"`，`exceptions` 数量、`exc_delta`（常量时）、`streams[]`（见 [BAM PNEXT 字段](#bam-pnext)）。
5. **解码**：
   - 先解 QNAME（SAM 预解码成 `decodedQnames`；BAM 先重建 `qname`）；
   - 按 QNAME 分组，count==2 且互指 POS 的记录直接取 mate POS；
   - 其余从异常流按记录序号 delta 定位并应用 delta/常量；
   - 对旧文件仍兼容 `pnext_delta` 模式（按行 delta 直接还原）。

---

### 5.12 TLEN 字段

<a id="sam-tlen"></a>

#### 何时可以重建

记录必须满足：

- `FLAG & 0x1`（paired）非 0；
- 本记录 mapped：`(FLAG & 0x4)==0`；
- mate mapped：`(FLAG & 0x8)==0`；
- POS、PNEXT、REFID/RNAME 合法；
- mate 在同一个参考上（SAM `RNEXT == "="` 或等于 `RNAME`，BAM `nextRefId == refId`）。

否则推断值为 0。

#### 公式（`samTemplateLen`）

- `selfSpan`：本记录 CIGAR 的 reference-consuming span（M/D/N/=/X 长度和）；
- `mateSpan`：按 `(pnext, pos)` 反查 mate 的 CIGAR span（找不到按 0 处理，仅影响压缩率，不影响正确性）；
- 两种常见 aligner 约定：
  - **bwa / `minusOne=true`**：`TLEN = ... - 1`；
  - **minimap2 / `minusOne=false`**：`TLEN = ... - 0`；
- 若 `pos < nextPos`：`TLEN = nextPos + mateSpan - pos - conv`
- 若 `pos > nextPos`：`TLEN = -(pos + selfSpan - nextPos - conv)`
- 若 `pos == nextPos`：按正向公式 `nextPos + mateSpan - pos - conv`。

#### 编码步骤

1. 建 mate 索引（SAM `tlenMateIndex`，BAM `mateMap`）；
2. 对每条记录分别按 `minusOne=true/false` 计算公式值，统计与真实 TLEN 相同的条数；
3. 选匹配数多的约定（相等时选 `minusOne=true`），meta 写：
   - SAM：`tlen_conv=1/0`，`optimized=true/false`；
   - BAM：`mode="rebuild"`，`TLEN_R` 流头字节约定码；
4. 只收集重建值与真实值不一致的记录，异常流 = 约定字节（BAM）+ `(lineDelta uvarint, zigzag32 TLEN)` 对；
5. 若没有异常且所有 TLEN 都为 0：SAM 省略 TLEN 流；BAM 也可在 `allZero` 时直接返回；
6. 否则写异常流：
   - SAM `fieldMeta`：`optimized`、`tlen_conv`、`exc`；
   - BAM `streamMeta`：`TLEN_R`，`mode="rebuild"`（详见 [BAM TLEN 字段](#bam-tlen)）；
7. 解码端 `preDecodeForTLEN` 先解 POS/CIGAR/PNEXT，重建每条 TLEN，再用异常表覆盖输出。

---

### 5.13 SEQ 字段

<a id="sam-seq"></a>

#### 5.13.1 三来源判定

1. **文件参考可用**：`referenceUsableForSeq()` 检查 FASTA 与 @SQ 名称/长度是否对齐；每条记录还需 `seqRefEligible` 检查 mapped/pos/CIGAR/ref 范围合法且不超 `refMaxBase`。
2. **块内共识**（参考不可用）：
   - `SeqConsensusBuilder` 以块内 mapped reads 的比对区间生成一个/多个 consensus window；
   - SAM：`maxWindowBases = l>=8 ? 32MB : 2MB`；BAM：`l>=8 ? 32MB : 4MB`；最多 64 个窗口；
   - 先尽量用整段 span，若覆盖不足/窗口内有效覆盖低于阈值则选择 dense windows；
   - 窗口内碱基投票得到 2-bit squash + 覆盖/深度信息；窗口覆盖 reads 至少占块 bases 的 1/2 才保留，否则放弃共识；
   - 解码端从 `selfref` 子流读回窗口 squash，再用与参考相同的 diff 机制恢复 SEQ。
3. **无参考 raw**：整列 SEQ 文本列（含每行换行，若长度不一致需要分隔）交 coder，候选 `FC/ARITH_CTX`（fallback `FC`，l9 加 `BWT_CM`）。

#### 5.13.2 逐记录参考编码（`buildSeqRecordPayload`）

对每条记录按 CIGAR 走：

| CIGAR op | 参考位置 | 输出 payload |
|---|---|---|
| `M / = / X` | 前进 n | 每个碱基与参考 2-bit 做 XOR，产生 0~3 的差异码；匹配=0；非 ACGT 记录到异常流并写 0 |
| `I / S` | 不前进 | 自身碱基的 2-bit 码；layout 1 拆到 `ins` 流 |
| `D / N` | 前进 n | 不产生 read 碱基 |
| 记录无法用参考 | — | 写原始 ASCII 字符，供 `raw` 段或异常恢复 |

- `seqRecordUsesReference` 判断 mapped/pos/CIGAR/参考范围；CIGAR 与 SEQ 不一致时退回自身 2-bit 码且 `usedReference=false`（不进 raw 流）；
- `pReference->updateMatchedGene(base, span)` 标记实际使用的参考区间（解码端只读已标记/squash 区域）。

#### 5.13.3 SEQ 子流全集

| 子流名 | 内容 | 何时出现 | coder |
|---|---|---|---|
| `m` / `SEQR` | 参考差异/匹配流；或 RLE 的零 run 长度流 | 参考/共识可用 | `seqMatchCoder`（`FC/ARITH_CTX/ARITH_K`；l9 可 `BWT_CM`）或 RLE 时 `BWT_CM` |
| `mval` | RLE 非零差异字节 | `m` 触发 RLE 且有非零值 | `BWT_CM` |
| `ins` | layout 1 的 I/S 碱基 | 文件级 `seqSplitMode=1` 且非空 | `RANS` |
| `raw`（layout 2） | 不能使用参考的记录的原始碱基 | layout 2 且 raw 非空 | `FC`（长度窗口外 `BWT_CM`） |
| `nposd` / `nposr` / `npos` | N 位置：delta varint / gap+len runs / absolute uint32 | `N` 存在 | `BWT_CM` |
| `SEQ_EXC` | 非 ACGT 字符及其他非 N 异常 (delta pos, char) | 存在其他非 ACGT | `BWT_CM` |
| `baselen` | read 长度异常 | 见 5.13.4 | `BWT_CM` |
| `selfref` | 每个块的 consensus 窗口 2-bit squash | 无外部参考、走 consensus | `BWT_CM`/profile coder（默认 `BWT_CM`） |

#### 5.13.4 长度（baselen）规则

- CIGAR 可推出 SEQ 长度（M/I/S/=/X 之和）；若不相等（如 `SEQ='*'`、无 CIGAR、长度异常）才把该记录写进 `baselen` 异常流：`(line delta, length)`，长度只出现异常记录，流交 `BWT_CM`；无异常仍写一个 1 字节占位/空流。
- 无参考路径中 read 长度不一致时，在每行末尾补/保留 `\n` 作为分隔（`addLength=1`），长度固定时不需要；序列列本身仍是一个连续字节流。
- FASTQ 的 `baselen` 规则与参考映射流程不同，见 [4.3 FASTQ SEQ 列](#fastq-seq)。

#### 5.13.5 SEQ 多布局：single / m+ins / m+raw

- **layout 0（single）**：
  - 匹配差异流（+I/S）合并为一条流；
  - 若 ≥98% 零则走 RLE（`m` run + `mval` value），否则整块一条 `m/SEQR`；
- **layout 1（m + ins，文件级）**：
  - `selectSeqReferenceCoder` 在样本上比较 single 与 `mat + ins`；
  - 条件：mat 非空、I/S 碱基占比 ≥10%、`-l < 9`；
  - 判定：`split + 64 + split/100 < single`（超过 1% 且覆盖开销）；
  - 启用后每条 ref-coded 记录的 M/=/X 进 `mat`，I/S 进 `ins`；`ins` 固定 `RANS`；
- **layout 2（m + raw，逐块 trial）**：
  - 候选条件：`splitRawBuf` 非空、`splitMatchBuf` 非空、未触发 RLE、`seqAnyUsedReference`、且 `(baseNCount!=0 || level>=9)`；
  - 先把 single 编码写完，再 trial：
    - `m` 以 `BWT_CM` 编码（若稀疏 RLE 则 run/val `BWT_CM`）；
    - `raw` 用 `FC`（长度窗口内）或 `BWT_CM`；
  - 只有 `split + 256B < single` 才回滚并改写为 layout 2；否则保持 single。

#### 5.13.6 SEQ coder 选择

- 文件级预选 `selectSeqReferenceCoder`：
  - 采样 2MB SEQ，按真实 CIGAR 构建 2-bit diff payload，同时决定：
    - `seqMatchCoder`（`FC/ARITH_K/ARITH_CTX`；l9 在 `FC/BWT_CM` 比较）；
    - `seqSplitMode`（layout 1）；
    - `nposForm`（N 位置形式）；
- 运行期 `chooseSeqMatchCoder`：
  - 采样 block 1、8、32、128（每块一次），比较 `FC / ARITH_CTX / ARITH_K` 的输出大小与耗时；
  - `seqDecideCoder` 规则：
    - `FC` 节省 ≥3%（文件 >=8GB 时 ≥10%）才选 FC；
    - 否则 `ARITH_CTX` 若比 order-1 小 ≥5% 才选；
    - 否则 `ARITH_K`；
  - 短读 unmapped/纯 ACGT 可请求 `ARITH_K noPack`；
  - 结果写 `PreprocessInfo.seqChosenCoder`，后续块复用；`-l9` 关闭 probe，直接使用预选；`baseNCount>0`/RLE 时不走 probe；
- 解压端按每个 stream 的 `coder.magic` 解码，`seqlayout` 决定如何从 `m/mval/ins/raw/selfref` 重组每条记录，`npos`/`baselen` 回填；
- **BAM**：`selectBamSeqReferenceCoder` 直接从 `BamColumns` 构造等价的 2 MB SEQ 样本（`lSeq=0` 按 `*`、CIGAR 文本解析、@SQ `chrId` 映射），共用 `runSeqRefTrial` 完成 payload/RLE/split/`nposForm` 决策；块内编码见 [BAM SEQ 字段](#bam-seq)。
- FASTQ GEN2 的参考映射流程见 [4.3 FASTQ SEQ 列](#fastq-seq)，BAM 的列来源与差异见 [BAM SEQ 字段](#bam-seq)。

---

### 5.14 QUAL 字段

<a id="sam-qual"></a>

#### 5.14.1 记录级输入

质量 coder 不把 QUAL 当纯文本列，而是按记录喂：

```
encode_record(qual, qualLen, seq, seqLen, strand)
```

- SAM/FASTQ：每条记录的 QUAL 与其 SEQ 作为上下文；
- BAM：`cols->qual` 是 ASCII（`lSeq` 长度，缺失记录是 `*`），按记录喂 coder；反向标志取 `FLAG & 0x10`（仅 `fcv2` 需要 `strand`）；
- FASTQ：strand 固定 false（forward）；
- 解压端按记录长度切 QUAL 流，并用同记录解码后的 SEQ 作上下文。

#### 5.14.2 质量 coder

`coder_qual`：

1. 质量字符 ASCII 转 `q = qual[i] - '!'`；
2. 量化：`q' = (q + round) >> QUANT_Q`（`QUANT_Q=1`，`round=1`）；
3. 上下文：
   - base 上下文 `L[s]` 映射 A/C/G/T/N（大小写归一；其它归 N 桶）；
   - `s_ctx_len=1`，`q_ctx_len=2`；
   - `q_prev_ctx` 保存前两个量化质量（各 `Q_LOG=6` 位）；
   - GEN2 语义还带 SSE 上下文（前 16 个累计平均质量桶）；
   - 上下文总数 `ctx_cnt`，每上下文有 `QUAL_MODEL_ENGINE` 频率模型；
4. 逐符号算术/区间编码；可用 `qualityfreq` 频率表初始化模型权重。

`coder_fcv2`：

1. 5 个模型 `m0..m4`：cycle position bucket、前值、base、strand/方向、全局等不同粒度；
2. 每个质量符号按 bit 做 log-odds 混合 + 二元区间编码；
3. 记录级支持 `strand`、read length、`Fcv2Cfg`（cycleMax/cycleBucket/prevShift/useDedup/counterMode）；
4. 可带 prior 快照：reader 收集最多 45MB 样本训练 Huffman 树/计数，写 auxiliary block；流头写参数/版本、prior 地址；
5. 平均读长 >=500bp 或质量字母表 >64 时被 `QualSelector` 排除，不做 fcv2 候选。

`coder_qcm`：

- 作为普通字节流 coder 放在 QUAL 候选表，按 `encode_line` 逐记录喂；
- 块头写排序后 alphabet 和值数量；
- 三阶 PPM（全局 / order1 / order2）插值平滑，bit tree + range coder；
- alphabet >128 关闭 order2；
- 解码按每条 QUAL 长度调用 `decode_line`。

#### 5.14.3 文件级选择、prior 和多块确认

- 采样：`QualSelector::select` 按记录采样最多 32MB（QUAL+SEQ+strand）；
- 候选来自 QUAL 字段表：`{QUAL, FCV2, QCM}`（l9 加 `BWT_CM`）；每个候选按完整记录编码比较大小和参数 tier；
- `qualPriorPaysOff`：若估算全文件 QUAL ≥150MB 且 fcv2 被选，训练 prior；
- **BAM 首块采样**：`extractBamInitialQualSamples` 直接从 `BamColumns` 生成记录级样本，候选来自 BAM QUAL 配置；`sampleBudget`/`QUAL_TRIAL_MAX` 预算语义与旧渲染样本一致；
- `qualCoderOverride` 多块确认（仅 QCM/QUAL 之间）：
  - 首块之后，reader 后续块取中部 2MB 样本重跑 QCM vs QUAL；
  - QCM→QUAL：1 块内领先就切换（同时更快更小）；
  - QUAL→QCM：需要 2 块且累计小 ≥2%；
  - 最多 4 块；每块编码前快照 `qualCoderSnapshot`，由 `compressQuality` 优先使用；每块 meta 记录自己实际 coder。

#### 5.14.4 QUAL 辅助流与缺失值

- **qualityfreq 流**：
  - 写 `(quality value, weight)` 对 `uint16` 数组，`BWT_CM` 压缩；SAM/BAM/FASTQ 每个 QUAL 块/流都携带；
  - 用于解码端重建频率表/初始化 decoder（`coder_qual`/`fcv2`/`qcm` 的字母表/权重）；
- **qmiss 流（SAM/BAM）**：
  - SAM 文本中 QUAL 单个 `*` 表示“缺失质量”，与真实单字符 `*`（Phred 9 / ASCII 42）文本上无法区分；
  - 解码端用 `qmiss` 位图（1 bit/记录）标记真正缺失；
  - 编码端在 `encodeQualRecords` 把缺失 `*` 扩展为 `seqLen` 个 `*` 再编码（保持每条 QUAL 长度与 SEQ 一致），同时置 `missingFlags[contentIdx]=1`；
  - 若一列全是 `*` 且长度 >1（真实 Phred 9 全质量）也要写 qmiss 流，防止被误判为缺失；
  - 只有块内存在缺失/全 `*` 时才写 `qmiss` 流，meta 写 `sname="qmiss"`、`count`；否则不写；
  - BAM 类似：`cols->qualMissing` 记录 all-0xFF 缺失；`encodeQualMissing` 写位图；QUAL stream meta 记 `qmiss_known=1`（详见 [BAM QUAL 字段](#bam-qual)）；
  - 解码 `decompressQuality` 读 `qmiss` 位图：missing 记录输出 `*`，非 missing 输出解码字节；
- **QUAL 元数据**：
  - `streams[0]`：质量主编码流（`dstlen/srclen/coder/prior`）；
  - `streams[1]`：`qualityfreq`；
  - `streams[2]`（可选）：`qmiss`；
  - BAM `QUAL` stream meta 另有 `mode="qual"`、`qual_freq`、`qmiss_known`；
  - 解码端按 stream magic 选择 `makeQualDecoder`，非 QUAL 专用 magic 按普通字节流 decoder 处理。

---

### 5.15 OPTION 字段

<a id="sam-option"></a>

OPTION 是 SAM 第 12 列起（BAM aux）的可变 tag 集合，按优先级尝试三级处理。

#### 5.15.1 第 1 级：`tag_split`（per-tag + MD/NM 重算）

（`compressOptionField`）

- 前置条件：
  - `pRefeGene != nullptr` 且 `referenceUsableForSeq()`；
  - 块内出现 `MD:Z:` 和 `NM:i:`（快速前缀扫描 1MB 即可）；
- 解析所有记录 OPTION：
  - 每个 tag 按 `name:type:value` 拆出；
  - 同名 tag 必须同 type，否则整块放弃 tag_split；
  - 建立 `tagDict`（first-seen 顺序）、每个 tag 的 `tagVals` 值列表，以及每条记录的 tag id 序列 `recIds`；
- 重算 MD/NM：
  - 对每条有 MD/NM 的记录，根据 FLAG/RNAME/POS/CIGAR/SEQ 用参考计算 `derivedMd`、`derivedNm`；
  - MD 比较字符串，NM 比较数值文本；
  - 每条值写 `derivedFlags`（0=可重算且与存储值一致，1=异常/需存原值）；异常 MD/NM 原文按行追加到 `derivedExcs`；
  - 所有 MD/NM 值中可重算比例 `<50%` 时放弃 tag_split，回退 strip；
- 生成文件级 `SamOptionPlan`（reader 侧线程）：
  - 首数据块触发 `buildSamOptionPlan`，对每个 `(tag,type)` 试压候选布局，把胜者布局列表写入 `SamOptionPlan{layout}`；
  - 后续块直接按计划布局编码，只有 plan 未覆盖或无法生成时回退块内完整 trial；
- 每 tag 一个流 `tag`，候选布局：
  1. `text`：每个值逐行（换行结尾）拼成文本列，交 `BWT_CM`；
  2. `varint`（仅整数 tag `c/C/s/S/i/I`）：每个值转 varint 拼接；
  3. `dvarint`（仅整数 tag）：`v - prev` 的 zigzag delta varint；
  4. `derived`（MD/NM 可重算时）：`derivedFlags` 每值一字节 + 异常值文本按行拼接；
- 每个候选 blob 通过 `makeProfileEncoder(..., CoderType::BWT_CM, false, 0)`（即 `BWT_CM`）编码比较，取最小者；
- 另写 `ids` 流：每记录 tag 序号列表（按 tagDict id，逗号分隔文本，逐行喂 `BWT_CM`）；
- field meta：`mode="tag_split"`、`tags`（name,type 列表）、每 tag 流的 `enc/srclen/dstlen/coder`、`ids` 流；
- 若 `usedDerivedEncoding` 为 true，标记参考已使用。

#### 5.15.2 第 2 级：strip（`opt_strip` / `opt_strip_t`）

（`compressOptionStrip`）

- 不依赖参考/不要求 MD/NM；把每行 OPTION 按 `\t` 拆成 segment：
  - 每个 segment 解析 `name:type:value`；若不含两个冒号，则整个 segment 作为 `verbatim`（原样值，不解类型）；
  - 记录中 `name,type` 序列相同的归为同一个 `sequence` 编号（最多 4096 种 sequence）；
- 生成：
  - `sequences` 表（field meta `seqs`）：每个 sequence 是若干 segment 的 `verbatim/name/type` 描述；
  - **sidx 流**：每记录一个 sequence 编号文本 `"%d\n"`（十进制文本经 BWT 更小）；按字段默认 coder（`BWT_CM/FC/AFFIX`，行式）编码；
  - **vals 流**：按记录顺序拼接每个 segment 的**值**：
    - `text` 形态（`opt_strip`）：值用 `\t` 分隔，行尾 `\n`；verbatim 写整段原文；
    - `typed` 形态（`opt_strip_t`）：
      - `i`：有符号整数 → zigzag varint
      - `I`：无符号整数 → uvarint
      - `A`：单字符 → 1 字节
      - `Z/H/f/B`：原始值 → varint 长度 + 原字节
      - verbatim：varint 长度 + 整段原字节
      - 任一值解析失败则 `typedOk=false`，放弃 typed；
    - `sidx` 用行式 coder；`vals` 先用字段默认 coder（`BWT_CM/FC/AFFIX`）；typed vals 若长度在 FC 窗口内会额外试 `coder_fc`，更小则用 FC；
  - `typed` 必须比 `text` 小至少 8 字节（`typedDst + 8 < textDst`）才采用；
- 元数据：`mode="opt_strip"` 或 `"opt_strip_t"`，`seqs`，`streams` 两条（`sname="sidx"`、`"vals"`）；
- 解码：
  - 先整块解 `sidx` 和 `vals`（typed vals 一次性解成字节缓冲，按 `tlen=vals.scrlen`）；
  - 每条记录按 sequence id 查 `seqs`，从 vals 缓冲按 `typed` 规则取每个 segment 值/verbatim，重建 `TAG:TYPE:VALUE` 用 tab 拼接；
  - OPTION 是最后字段，解码为 deferred 整块处理，不影响前面列。

#### 5.15.3 第 3 级：plain（`compressRegularField`）

- 前两级不适用/失败时，将整列 OPTION（每行字段文本含换行）作为普通文本列；
- 按 OPTION 字段默认 coder（`BWT_CM/FC/AFFIX_MATCH`）逐行/整块压缩；
- 字段值缺失的行写 `\n` 占位，解码按列恢复；
- BAM 的 TAGS 结构化处理与 SAM OPTION 共享 strip/typed/MD-NM 派生思想，BAM 特有流程见 [BAM TAGS/OPTION 字段](#bam-tags)。

---

## 6. BAM 压缩算法

<a id="bam-compression"></a>

### 6.1 BAM 专用结构化列路径

BAM 不走“BAM → SAM 文本再按 SAM 文本压”的主路径，而是：

1. 输入是 BGZF 压缩的 BAM；读取时先并行解 BGZF（`BamGzBlockReader` / BGZF 并行解码）；
2. **文件头（SAM 文本形式）单独成块**；数据块按与 SAM 相同的 reads 数 + bases 上限切分；
3. `BamBlockReader` 把每条 BAM 记录按原始字节保存为 `[u32 size][record]...`；
4. `BamColumns::parseRecordStream` 把记录解析为列：
   - 固定数组：`flag/refId/pos/mapq/nextRefId/nextPos/tlen`；
   - QNAME：连续字符 + 每记录长度；
   - CIGAR：op 列表 + 每记录 op 数；
   - SEQ：4-bit 展开为碱基字符 + 长度；
   - QUAL：ASCII 质量字符（`l_seq` 长度，缺失则 `*`）+ `qualMissing` 标记；
   - TAGS：连续原始 aux 字节 + 每记录长度；
5. 每个字段按 `kBamFieldCoderConfig` 的预选裁决选择 coder，写独立 stream/meta；
6. 解码端 `BamBlockDecoder` 按 stream meta 还原各列并重新组装 BAM 记录，输出 BGZF；
7. 块内每个 stream 的校验和汇总为块级 `colchk`（列级规范流哈希），解压时校验列数据完整性；
8. BAM 头块仍是 SAM 文本形式 header 块，单独压缩；解压回 BAM 时再组装 BAM header。

其中第 5 步的字段级预选由 `CodecSelector::analyzeBam` 直接基于 `BamColumns` 完成，使用独立的 `kBamFieldCoderConfig`（当前与 SAM 表一致但独立维护）；CIGAR/aux tag 的试压字段文本由 `src/bam_field_format.h` 共享生成。预选不构造 SAM 文本样本，详细流程见 [2.6 BAM 专用预选实现](#bam-preselect)。

字段通用的 varint/delta/异常流/RLE 原语见 [5.3 公共编码原语](#common-primitives)。

### 6.2 字段总览

| BAM 字段 | 核心处理 | 详细说明 |
|---|---|---|
| QNAME | `\n` 分隔的列，复用三布局/子布局；混合格式按 10k 记录分组 | [6.3 QNAME 字段](#bam-qname) |
| FLAG | u16 列或 dictionary + bitpack 索引 | [6.4 FLAG 字段](#bam-flag) |
| RNAME | reference id delta zigzag varint | [6.5 RNAME 字段](#bam-rname) |
| POS | 同 SAM delta LEB128 + POS prior | [6.6 POS 字段](#bam-pos) |
| MAPQ | u8 列或 dictionary + bitpack 索引 | [6.7 MAPQ 字段](#bam-mapq) |
| CIGAR | 还原为文本 CIGAR 后按 SAM CIGAR 列压缩 | [6.8 CIGAR 字段](#bam-cigar) |
| RNEXT | `varint-delta / diffexc / const` 三选一 | [6.9 RNEXT 字段](#bam-rnext) |
| PNEXT | 同 SAM 的 QNAME 配对重建 + 异常流 | [6.10 PNEXT 字段](#bam-pnext) |
| TLEN | 同 SAM 的公式重建 + 约定投票 + 异常流 | [6.11 TLEN 字段](#bam-tlen) |
| SEQ | 列上参考 XOR / consensus / raw 多流 | [6.12 SEQ 字段](#bam-seq) |
| QUAL | 记录级 `QUAL/FCV2/QCM` + `qual_freq`/`qmiss` | [6.13 QUAL 字段](#bam-qual) |
| TAGS | sequence 表 + typed/text + per-tag/combined/raw 候选 | [6.14 TAGS/OPTION 字段](#bam-tags) |

### 6.3 QNAME 字段

<a id="bam-qname"></a>

- 输入：`cols->qname + qnameLen` 先拼成 `name + '\n'` 的连续列；
- 编码：复用 [SAM QNAME 字段](#sam-qname) 的三布局与全部子布局（affix 分段 / `coder_qname` / dedup；子布局 `text/const/numeric/cnt/intd/intu/dict/hexd` 完全一致），不再生成完整 SAM 文本；
- **BAM 特有点**：
  - 预选与确认：首块由 `selectBamQnameLayout` 直接从 `BamColumns` 构造 QNAME-only 样本试压三布局；后续块由 `confirmBamQnameLayout` 从原始记录流提取 QNAME 行确认；
  - 混合格式分块：当一个块 QNAME 格式混杂（部分名字含额外分隔符）且记录数 >10,000 时，按 `kQnameChunk=10000` 记录分组；纯格式组可独立采用更合适的 layout，同质块保持整块上下文；
  - 分组编码时写 `qrecs`（该组记录数）和 `qbase`（该组在块内起始记录号）；
  - 无法拆分时 fallback 到整列 `BWT_CM`（不直接退化到 `coder_qname` 整列）；
  - 解码端直接从 `samqname` 子流重建 `qname` 数组，供 PNEXT/TLEN/输出 BAM 使用。

### 6.4 FLAG 字段

<a id="bam-flag"></a>

- 直接使用 BAM 固定列 `cols->flag`（u16）；
- 数值列处理同 [SAM FLAG 字段](#sam-flag) 的定长数值列思路，但增加 **dictionary + bitpack** 候选：
  1. 按 first-seen 顺序建立 `value -> id` 表；
  2. 表项数 n 时位宽 `width = max(1, ceil(log2(n)))`（最多 16）；
  3. 每记录 id 按 `width` 位 little-endian bitpack 为 `packed`；
  4. 分别用 `BWT_CM` 试压 raw 列与 packed 列，`dictDst + 8 < rawDst` 才采用 dictpack；
  5. `mode="dictpack"` 时 meta 写 `width/table`，否则 `mode="u16"`；
- 最终按字段选定 coder 编码（`BWT_CM/FC`）；解码按 mode 还原表/位图，再还原 u16 数组。

### 6.5 RNAME 字段

<a id="bam-rname"></a>

- 每条记录存 reference id（`refId`，`-1` 表示 `*`）；
- 按记录顺序写 `refId[i] - prevRefId` 的 **zigzag delta varint**（初始 `prevRefId=0`，适合坐标排序文件）；
- 字段 coder 按 RNAME 预选（`BWT_CM/FC`）；
- 解码累加 delta 还原 `refId` 数组；输出 BAM 时直接用 refId，必要时通过 @SQ 表渲染名称；
- 与 SAM 的“索引流 + 名称字典流”不同，但语义等价。

### 6.6 POS 字段

<a id="bam-pos"></a>

- BAM 输入 POS 为 0-based；编码前统一转为 `val = (pos < 0) ? 0 : pos + 1`（unmapped `-1` → 0）；
- 其余与 [SAM POS 字段](#sam-pos) 完全相同：
  - `delta = val - prev`，`refId` 变化时 `prev` 和基线重置为 0；
  - 写无符号 LEB128 varint；
  - `selectPosDeltaCoder` 比较 `BWT_CM` 与 `ARITH`；ARITH 胜出且估算 >=100KB 时生成 512B POS prior；
- BAM 元数据 mode 为 `"varint-delta"`（SAM 为 `"pos_delta"`）；
- 解码累加 delta 后直接恢复 0-based POS（或渲染 SAM 时 +1）。

### 6.7 MAPQ 字段

<a id="bam-mapq"></a>

- 直接使用 BAM 固定列 `cols->mapq`（u8）；
- 与 FLAG 一样增加 **dictionary + bitpack** 候选：
  - first-seen 值表，位宽 `width = max(1, ceil(log2(n)))`（最多 8）；
  - `dictDst + 8 < rawDst` 采用 `mode="dictpack"`，meta 写 `width/table`；
  - 否则 `mode="u8"`；
- 最终按 MAPQ 字段 coder 编码；解码按 mode 还原 u8 数组。

### 6.8 CIGAR 字段

<a id="bam-cigar"></a>

- `encodeCigarText`：
  - 从 `cols->cigar`、`cols->cigarLen` 还原标准文本 CIGAR（`<len><op>` + 记录末尾 `\t`，空为 `*`）；
  - 逐行喂 `makeFieldEncoder(SAM_CIGAR, BWT_CM, ..., lineMode=true)`，编码算法与 [SAM CIGAR 字段](#sam-cigar) 相同；若字段选中 `FC`（不支持行式）则自动降级为 `BWT_CM`；
  - meta：`mode="cigar-text"`、`srclen/dstlen/coder`；
- 解码按文本还原 CIGAR 字符串并重新解析 op 列表；
- BAM 同时保留 `cigarLen`/op 信息用于内部重建 TLEN span、SEQ 参考 walk；CIGAR 本身不写 `CIGAR_N` 二进制列（该表示已不再使用）。

### 6.9 RNEXT 字段

<a id="bam-rnext"></a>

- 存 `nextRefId`（`-1` 表示 `*`）；编码生成三种候选并比较（`+8B` 门槛）：
  1. `varint-delta`：`nextRefId[i] - prevNextRefId` 的 zigzag delta varint；
  2. `diffexc`：大多数记录满足 `nextRefId == refId`，只存不等于的记录：
     - 头 uvarint `nExc`；
     - 每个异常：`记录序号 - prevRecord` uvarint + `nextRefId` zigzag varint；
  3. `const`：所有记录 `nextRefId` 相同，只存一个 zigzag varint；
- 取最小写 `mode="varint-delta"/"diffexc"/"const"`，meta 存 `srclen/dstlen/coder`；
- 解码按 mode 重建 `nextRefId` 数组；与 SAM 的索引+名称流不同，BAM 直接保留 reference id。

### 6.10 PNEXT 字段

<a id="bam-pnext"></a>

- **与 SAM 的配对重建算法相同**：见 [SAM PNEXT 字段](#sam-pnext) 的配对资格、QNAME 分组 `count==2`、互指 POS 判定、异常 delta 与常量 delta 规则；
- BAM 差异：
  - 输入列为 `cols->qname/qnameLen`、`cols->flag`、`cols->pos`、`cols->nextPos`；
  - 无 mate 时 BAM `nextPos = -1`，异常 delta 为 `-1 - pos`；SAM 文本对应 0/`*`；
  - stream meta：`mode="pnext_qname_rebuild"`、`exceptions` 数量、`exc_delta`（常量时）；子流名为 `streams[0]`，`srclen/dstlen/coder`；
  - 异常流 coder 固定 `BWT_CM`；
  - 解码前先解 QNAME 按组配对，再按异常记录序号 delta/常量重建 `nextPos`；规范 PNEXT 列参与 `colchk` 校验。

### 6.11 TLEN 字段

<a id="bam-tlen"></a>

- **公式、合法条件、bwa/minimap2 约定投票、异常 delta 编码与 SAM 相同**：见 [SAM TLEN 字段](#sam-tlen)；
- BAM 差异：
  - `selfSpan` 由 `cols->cigar` 计算，`mateSpan` 通过块内 `(pos, nextPos)` 反查 mate 得到；
  - 逐块统计 `minusOne=true/false` 的匹配条数，选匹配多者（相等取 `minusOne=true`）；
  - 异常流 `TLEN_R`：第 1 字节为约定标记（1=`minusOne`, 0=plain），后跟 `(lineDelta uvarint, zigzag32 TLEN)`；
  - 无异常且所有 TLEN 为 0 时直接不写流；无异常但有非零值时仍写仅含约定字节的流；
  - 元数据：`mode="rebuild"`、`TLEN_R` 的 `srclen/dstlen/coder`；
  - 解码时在 `emitBamRecords` 前先由 POS/PNEXT/CIGAR 重建 `tlen` 数组，再用异常覆盖。

### 6.12 SEQ 字段

<a id="bam-seq"></a>

- **基础编码语义与 SAM 相同**：参考判定、CIGAR walk、2-bit XOR 差异、I/S 拆分、RLE 98% 零 run、N/非 ACGT 异常流、`m+ins`/`m+raw` 布局、baselen 异常流、SEQ coder probe 规则统一见 [SAM SEQ 字段](#sam-seq)，BAM 直接消费 `BamColumns`，不生成 SAM 文本；
- **BAM 数据来源**：
  - `cols->seq` 是解析时从 BAM 4-bit 展开的碱基字符数组，`cols->lSeq` 是每记录长度，`cols->cigar` 为 op 列表；
  - `encodeSeqColumnRef()` 入口：
    1. `noRef = !referenceUsableForSeq()`；每条记录用 `seqRefEligible` 判断是否可参考；
    2. **参考可用**：`buildSeqReferenceDiff()` 按 CIGAR 生成：
       - ref-coded 记录：M/=/X 写 2-bit `base ^ ref`（XOR）差异；I/S 合并或拆入 `insBuf`；非 ACGT 位置记入 `seqExcPos_/seqExcCh_` 并写 0；
       - 不能使用参考的记录：写原始 ASCII/2-bit codes 到 `diffRaw`；
       - 若 `diff` 与 `diffRaw` 都非空：`encodeSeqSplitDiffColumn()`：
         - `match` 流稀疏时走 RLE（`SEQR_RUN`+`SEQR_VAL`，`BWT_CM`）；否则固定 `BWT_CM`；
         - `raw` 流编码为 `SEQR_RAW`（FC 窗口内用 `FC`，否则 `BWT_CM`）；
         - `ins` 流 `SEQR_INS` 用 `RANS`；
       - 只有 `diff` 时 `encodeSeqDiffColumn()`：
         - 若 `splitSeqMatchStream` 触发 RLE：`SEQR_RUN`/`SEQR_VAL` 用 `BWT_CM`；
         - 否则 `SEQR` 用 `seqMatchStreamCoder()`（`FC/ARITH_CTX/ARITH_K`，`-l9` 可 `BWT_CM`）；
         - `ins` 非空时附 `SEQR_INS`（`RANS`）；
       - 解码端按 `codes/xor/rle/rawsplit/insep` 等 meta 标志恢复；
    3. **参考不可用**：
       - 先尝试 `buildBamConsensus()` 构造块内 consensus window（`maxWindowBases = l>=8 ? 32MB : 4MB`，最多 64 个窗口，覆盖 reads 至少占块 bases 1/2 才保留）；
       - 成功则 `encodeSeqConsensus()`：写 `selfref` squash 子流 + 按参考 diff 同机制编码；
       - 失败或无参考时 `encodeSeqNoRefRaw()`：
         - 纯 ACGT 块不分配/填充 `codes` 向量；
         - 有 N/非 ACGT 时构造 `codes`（ACGT→0..3，非 ACGT→0 + 记录异常位置/字符）；
         - `selectNoRefLayout()` 只决策一次，按 block id 顺序确定性：比较 ASCII `cols->seq` 与 2-bit `codes` + N 位置流，取小者；`layout=0` 用 ASCII，`layout=1` 用 codes + `SEQ_NPOS`/`SEQ_EXC`；
         - `rawCoder` 由 `chooseSeqMatchCoder` 在 block 1/8/32/128 采样选择 `FC/ARITH_K/ARITH_CTX`（无 N 时 probe；BAM 用 `kBamToSamSizeScale` 将 BAM 体积折算到 SAM 文本阈值）；`aknopack` 可按短读 unmapped/纯 ACGT 设置；
         - 最终写 `SEQ` 流（`mode="bytes"`；layout=1 加 `codes=1` 和异常流）；
    4. **其他 BAM SEQ 子流命名**：`SEQR`/`SEQR_M`、`SEQR_RUN`、`SEQR_VAL`、`SEQR_RAW`、`SEQR_INS`、`SEQ_NPOS`、`SEQ_EXC`、`L_SEQ`、`selfref`；
    5. `L_SEQ` 遵循 SAM 的 baselen 规则：仅 CIGAR 推导长度与真实 `lSeq` 不一致时写异常 `(line delta, length)`，`BWT_CM`；
    6. SEQ coder 选择与切换按 [5.13.6](#sam-seq) 执行，BAM 中同样按 block id 做确定性的 probe 顺序等待；
- **预选**：`selectBamSeqReferenceCoder` 直接从列构造 2 MB 样本并共用 `runSeqRefTrial` 决定 match coder / split / nposForm，详见 [2.6 BAM 专用预选实现](#bam-preselect)；
- 解码端 `BamBlockDecoder` 按 stream meta 解码 `SEQ`/`SEQR`/异常/`selfref`，逐记录恢复 `cols->seq` 并重新验证/写 `SEQ` 输出。

### 6.13 QUAL 字段

<a id="bam-qual"></a>

- **核心质量 coder、prior、多块确认、频率表与 qmiss 机制与 SAM 完全相同**：见 [SAM QUAL 字段](#sam-qual)；
- **预选**：首块由 `extractBamInitialQualSamples` 直接从 `BamColumns` 构造记录级样本，候选来自 BAM QUAL 配置；多块确认使用结构化列采样 `collectBamQualSamplesInto`；
- BAM 差异与实现细节：
  - 输入 `BamColumns`：
    - `cols->qual` 是每条记录 `lSeq` 字节的 ASCII 质量字符（`rawPhred + 33`）；原 BAM 全 `0xFF` 缺失记录存为 `seqLen` 个 `*`；
    - `cols->qualMissing` 每记录 1 bit 标记原 BAM 是否 all-0xFF 缺失；
    - `cols->lSeq` 切成每条记录，按记录顺序喂 `qual_record_encoder`；
  - **档位/选择**：
    - coder 来自 QUAL 字段预选，候选 `{QUAL, FCV2, QCM}`（`-l9` 加 `BWT_CM`）；
    - `qualCoderOverride` 多块确认与 per-block `qualCoderSnapshot` 同 SAM；
    - fcv2 prior、prior 字母表覆盖检查同 SAM；
  - **QUAL 流与 meta**：
    - 主 QUAL 流写 `mode="qual"`、`srclen` 为 `cols->qual` 总字节数、`dstlen`、`coder`、`qual_freq` 频率表、`qmiss_known=1`；
    - `encodeQualMissing`：若 `qualMissing` 有任何 1，写 `Q_MISS` 位图流（`BWT_CM`），`sname="qmiss"`；否则不写但 `qmiss_known=1` 告诉解码端 `qualMissing` 全 0；
    - 解码 `applyQualSeqColumns` 读取 `QUAL` 流和可选 `Q_MISS`，按 `lSeq` 切分 `qualAll`；
    - `appendOneBamRecord` 按 `qualMissing` 决定写 `0xFF` 还是 ASCII 字节；
- 解码端支持旧文件（无 `qmiss_known`）的回退：所有字节为 `*` 视为缺失；新版始终写 `qmiss_known=1` 避免单字符 `*` 误判。

### 6.14 TAGS / OPTION 字段

<a id="bam-tags"></a>

BAM 的 TAGS 列是连续 aux 原始字节 + 每记录 `tagsLen`。`BamTagEncoder` 先解析 `(tag 2字符, type 1字符, value)`，整体思想与 SAM OPTION 的 strip/per-tag/MD-NM 派生一致，见 [SAM OPTION 字段](#sam-option)。BAM 具体流程：

#### 6.14.1 解析与序列表

1. 逐记录解析 aux：
   - 每个 tag 取出 `tag[2]`、`type[1]`、`value`；
   - canonical type：BAM 整数子类型 `c/C/s/S/i/I` 在 sequence 表中统一记为 `'i'`；真实 BAM 存储子类型通过 `typeSeqs`/`TAGS_TIDX` 记录；若全部值符合 canonical narrowest 类型规则，可设 `canontype=1` 省去 type 表；
   - 构建 `seqMap`：每条记录的 tag 序列 `(tag, canonical type)` 列表映射到 sequence id；
   - 写 `TAGS_SIDX`（每记录 sequence id 文本 `"%d\n"`，BWT_CM）；
   - 解析失败（未知类型、key sequence 超过 4096、aux 结构不合法）→ 直接 raw fallback。
2. **派生 MD/NM**：
   - 有可用参考时检测 MD/NM；逐记录用参考+CIGAR+SEQ 重算 MD/NM；
   - 每个值写 flag（0=一致，1=异常需存原值），异常文本按行拼接到 `TAGD_<tag>` 流（flags 字节 + 异常值）；
   - `deriveActive` 启用后，前 64 块在 `per-tag` 与 `combined` 布局间做确定性采样选择（按 block id/累计结果发布 `tagLayout`）。

#### 6.14.2 三种值布局候选

1. **combined（strip）布局**：
   - 按记录顺序把所有非派生 tag 值拼成 `combTyped`（typed）和 `combText`（text，遇到 tab/newline 等非法值则该块 `combTextOk=false`）；
   - `combTyped`：
     - integer 类型：`i`→zigzag varint，`I`→uvarint；
     - `A`→1 字节；
     - `Z/H`→varint 长度 + 内容；
     - `f/B`→varint 长度 + 原字节；
   - `combTyped` 额外试 `coder_fc`（长度窗口内），更小则用 FC；
   - `combText` 按字段默认 coder（`BWT_CM/FC/AFFIX`，行式）编码；
   - `combText` 在后续块可按 block 1 发布的 `tagTextSkip` 跳过（当 typed 明显更优且存在 integer tag 时）；
   - typed 比 text 小至少 8 字节才用 typed；
2. **per-tag 布局**：
   - 每个 `(tag,type)` 独立 tag 列，候选 `typed / text / dvarint`；
   - `dvarint` 为整数 `v - prev` 的 zigzag delta varint（同一 tag 列内连续值）；
   - 三种表示分别编码后取最小，长值再试 `coder_fc`，更小则用 FC；
   - 流名 `TAGV_<tag>`，meta `mode=tag-vals/tag-vals-text/tag-dvarint`；
3. **derived 布局**（有 MD/NM 派生时）：
   - `TAGD_<tag>` 流：每值 1 字节 flags + 异常值文本行；
   - meta `nvalues` 为 flag 数量；
   - 解码时 flag=0 由参考+CIGAR+SEQ 重算，flag=1 从异常流取原值。

#### 6.14.3 raw 候选与跳过策略

- 除 strip/per-tag 外，额外生成 raw 候选：
  - `TAGS_N`：每记录 aux 长度 uvarint；
  - `TAGS`：原始 aux 字节列；
  - raw 编码用 `BWT_CM`（长度流和字节流各一个 stream）；
  - 只有 `rawDst + rawLensDst <= stripDst` 才采用 raw 输出；
- 为避免无谓双编码，以下情况跳过 raw 试压：
  - 无 MD/NM 派生且 `20 <= tags/record < 48` 字节（中等 tag 密度，如 10 个紧凑 tag）；
  - 无派生且 `l5` 且 `tags/record >= 256B`（巨大 tag 负载；l8 保留试压，因为大块上 raw 可能胜出）；
- 解析失败或 strip 编码失败 → `rawFallback()` 直接写 `TAGS_N`+`TAGS`。

#### 6.14.4 提交与元数据

- `TAGS_SIDX` 头写 `optseq`（每个 sequence 的 `TTt` 拼接文本，行尾 `\n`）、`tagtyped`、`sidxtext=1`；
- 非 canonical 时写 `opttypes`（type 序列字符串表）与 `optdef` 默认 type id，并写 `TAGS_TIDX`（type 序列 id 的异常/默认流）；
- values 根据布局写：
  - combined：`TAGS_VALS`（typed 或 text，mode `tag-vals`/`tag-vals-text`）；
  - per-tag：每个 `TAGV_<tag>`；
- 选项流完成后写 `TAGS_SIDX`、可选 `TAGS_TIDX`、各 value 流与异常/派生流；
- 解码端按 `optseq`/`opttypes`/`sidxtxt` 重建每记录 tag 序列，再按 `tagtyped`/layout modes 解码值，最后拼装每条记录的 BAM aux 字节；
- 统计按 SAM_OPTION 字段记录。

### 6.15 BAM 原始二进制回退（raw-BAM / `bam_xform`）

针对 `SEQ='*'`（`l_seq=0`）较多、结构化列效果不佳的文件：

- 前 4 个 warm-up 块同时运行结构化列编码和 `BamRawBinaryCodecActuator` 候选；
- 决策是**确定性**的：按块 id/累计 warm-up 结果决定全文件 `bamTrialMode`，不依赖线程完成顺序；
- raw-BAM 二进制块内部先做可逆变换 `splitq1`：
  1. 记录数；
  2. 记录长度表；
  3. 32 字节 BAM core 按字节转置；
  4. QNAME、CIGAR、SEQ、QUAL（+33 旋转）、AUX 分区段；
- 然后整块交 `coder_fc`（长度不合适时 `BWT_CM`）；
- 解压按 `bam_xform` 反向还原原始 BAM 记录字节；
- 非 warm-up 块中高缺失率/周期抽样块也会与 structured columns 比较大小决定是否局部 raw fallback。

---

## 7. 解压流程与兼容性

### 7.1 解压分派

1. 按文件/块 meta 解码文件描述信息；
2. 读取数据块，校验 meta/数据/原始校验和；
3. 根据块 `blocktype` 和块 meta 选择 actuator：
   - FASTQ → `FastqDecompressActuator`；
   - `meta["sam"]` → `SamDecompressActuator`；
   - `meta["bam"]` → `BamDecompressActuator`；
   - `BINARY`（含 BAM raw-binary `bam_xform`）→ `BamRawBinaryDecompressActuator` 或通用 `BinaryDecompressActuator`；
4. 每个 stream 按 `coder.magic` 调用 `CoderFactory::makeFieldDecoder` / `makeQualDecoder`；
5. 输出路径：
   - 解压成原格式：BAM 使用 `-b` 输出 BAM（BGZF 封装）；SAM 可输出 SAM 文本；FASTQ 使用 `-z` 输出 gzip；
   - BAM `-b` 输出由 `BamWriter` 重新做 BGZF 并行压缩/写块。

### 7.2 兼容性设计

- 所有 stream 携带自身 `coder.magic` 和 meta；旧文件中使用旧 layout/旧 coder 时按 magic 和版本键分派；
- `pnext_delta` 等旧 PNEXT 模式保留解码；
- `pnext_qname_rebuild`、`opt_strip`、`opt_strip_t`、`seqlayout=0/1/2`、`selfref`、`qual`/`qmiss` 等模式都有显式 meta 版本/字段判定；
- 校验失败或 coder magic 未知会报错而不是静默输出错误数据。

---

## 8. 参数与场景选择建议

### 8.1 常用命令

```bash
# 压缩 SAM / BAM（默认 l5）
pbgz compress in.bam -o out.pbgz -l 5 -r ref.fa -N ref.fa.ni -n -t 16

# 解压 BAM（必须 -b 才能还原成 BAM；不要漏掉）
pbgz decompress out.pbgz -o out.bam -r ref.fa -N ref.fa.ni -b -t 16

# 压缩 FASTQ（有参考时 GEN2 可用参考映射；无参考也能压）
pbgz compress in.fastq.gz -o out.fastq.pbgz -n -t 16

# 解压 FASTQ 为 gzip
pbgz decompress out.fastq.pbgz -o out.fastq.gz -z -t 16
```

### 8.2 选型建议

| 场景 | 推荐 |
|---|---|
| 追求最小体积 | `-l 8`（BAM/SAM/FASTQ），有明确参考时传 `-r/-N/-n` |
| 短读 FASTQ 且参考可用 | GEN2 参考映射路径，`m/mpos/mpair` 子流压缩比显著优于纯文本 |
| 长读 FASTQ（>2048） | GEN3 无参考路径；`-l8` 更大块 + `FC`/BWT_CM，注意内存 |
| SAM/BAM 有参考 | `-r ref -N ref.ni -n`，参考 @SQ 必须与 FASTA 对齐；可启用 SEQ 参考 diff/consensus、MD/NM 派生、POS prior |
| SAM/BAM 0% mapped 或参考不匹配 | 不要传 `-r`（传了会白耗内存，且 SEQ 回退 selfref/无参考） |
| BAM 缺失 SEQ 较多（`*`） | 系统会在 warm-up 自动比较 raw-BAM 二进制候选，无需额外参数 |
| 样本极小 / 字段样本不足 64KB | 预选会跳过该字段，使用默认 coder，不影响正确性 |
| 极压缩 `-l9` | SEQ/QUAL 额外加入 `BWT_CM` 候选；关闭部分 SEQ probe；速度慢、内存高，仅在合适场景使用 |

### 8.3 正确性验收口径

- SAM/BAM 往返：解压回 BAM 后用 `samtools checksum`（check-all 模式）与原 BAM 比较；解压回 SAM 可用 `samtools view | md5sum` 比较；
- FASTQ：解压为 gzip 后流式解压比较（`pigz -dc | cmp` 或 hash 对比）；
- 同参数重复压缩字节应一致（当前实现通过确定性调度/快照保证）；
- 修改后的输出体积不得大于当前基线，时间需满足对应回归约束。

---

## 9. 源码索引

| 模块 | 文件 |
|---|---|
| 容器格式/读写 | `src/pbgz_file*`、`src/pbgz_file_wrapper*` |
| 块切分/格式探测/读写 | `src/block_wrapper.{h,cpp}` |
| 块模型与块内字段元数据 | `src/io_block.h`、`src/preprocess_info.h` |
| 文件级预选/QUAL 确认 | `src/codec_selector.{h,cpp}`、`src/qual_selector.{h,cpp}` |
| 字段候选表 | `src/field_coder_config.h`（SAM/FASTQ/BAM 各自独立表） |
| coder 注册/工厂 | `src/coder_factory.{h,cpp}`、`src/qual_coder_factory.cpp` |
| BWT/FC/AFFIX/ARITH/RANS/QCM 等 coder | `src/coder/*.h`、`src/coder/coder_fcv2.cpp` |
| FASTQ 压缩/解压 | `src/fastq_actuator.{h,cpp}` |
| SAM 字段压缩/解压、OPTION、QNAME、SEQ | `src/sam_actuator.{h,cpp}`、`src/sam_qname_column.{h,cpp}`、`src/sam_seq_payload.{h,cpp}`、`src/seq_stream_util.h`、`src/seq_consensus.{h,cpp}` |
| BAM 结构化列压缩/解压 | `src/bam_actuator.{h,cpp}`、`src/bam_columns.h`、`src/bam_record.h`、`src/bam_raw_actuator.{h,cpp}`、`src/bam_field_format.h` |
| 多线程流水线/旁路 | `src/compress_engine.cpp`、`src/decompress_engine.cpp`、`src/pbgz_engine.cpp` |
| 解压/压缩端 BGZF | `src/bgzf_parallel.h`、`src/block_wrapper.cpp` |
| 参考索引/内存 | `src/reference.{h,cpp}` |
