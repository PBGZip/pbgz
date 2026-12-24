# 使用支持 PBGZ 的 samtools

本文面向使用者，说明如何构建并使用带 `.pbgz` 支持的 samtools 1.23.1 / 1.24.1 / 1.25。
PBGZ 目前不是 htslib 上游原生格式，需要使用本仓库提供的补丁构建。

## 1. 构建

准备对应版本的 samtools 源码（需要 `htslib/` 目录；若 tarball 将 htslib 单独发布，
用 `HTSLIB_SRC` 或把 `htslib-<version>/` 放在 samtools 同级目录），执行：

```bash
cd /path/to/samtools-adapter

./integration/htslib-pbgz/build-samtools-pbgz.sh \
    /path/to/samtools-1.24.1
```

脚本会从源码的 `version.sh` 读取版本，并自动选择
`integration/htslib-pbgz/patches/<version>/` 下对应的补丁。当前支持：

```text
samtools 1.23.1
samtools 1.24.1
samtools 1.25
```

脚本会：

1. 构建 `pbgz_core` / `pbgz_api` / `pbgz_hts`；
2. 把 samtools 源码复制到 `build-samtools-pbgz/`，不修改原源码；
3. 在新副本中执行 `./configure --with-htslib=htslib`；
4. 按版本应用 htslib / samtools 补丁；
5. 构建并链接 pbgz 静态库。

输出：

```text
build-samtools-pbgz/samtools
```

可用环境变量：

```bash
WORK=/tmp/samtools-pbgz JOBS=16 \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.24.1
```

如果系统没有 ncurses：

```bash
CONFIGURE_ARGS="--without-curses" \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.25
```

下面的示例假设：

```bash
SAMTOOLS=/path/to/samtools-adapter/build-samtools-pbgz/samtools
```

### 1.1 BGZF 输出使用 libdeflate

本仓库自带的 libdeflate 同时用于：

- pbgz CLI `decompress -b` 的 BGZF 输出（`BamWriter`）；
- 内置 htslib 的 BGZF 读写（构建脚本给 htslib 传 `--with-libdeflate`）。

压缩级别为 6，与 zlib 默认级别对齐。相比 zlib，BGZF 写入通常更快，输出大小可能
略有变化（同一份数据可能更小或大 0.5% 左右）；BAM 内容本身不变。

## 2. 快速开始

```bash
# BAM -> pbgz
$SAMTOOLS view -O pbgz -o out.pbgz in.bam

# 读取 pbgz
$SAMTOOLS view out.pbgz

# 检查文件是否完整
$SAMTOOLS quickcheck out.pbgz

# 建索引
$SAMTOOLS index out.pbgz

# 区域查询
$SAMTOOLS view out.pbgz chr1:1000-2000

# 统计
$SAMTOOLS flagstat out.pbgz
$SAMTOOLS idxstats out.pbgz
```

## 3. 写 pbgz

### 3.1 默认 archive 模式

```bash
$SAMTOOLS view -O pbgz -o out.pbgz in.bam
```

archive 模式是 pbgz 默认模式，压缩率更高；BAM 输入直接按结构化 BAM 列组织，不转换为 SAM 文本。

### 3.2 fast 模式

```bash
$SAMTOOLS view -O pbgz,mode=fast -o fast.pbgz in.bam
```

fast 模式使用更快的编码档位（BAM 同样使用结构化列），速度更快，压缩率略低；读取方式与 archive 相同，且同样不经过 SAM 文本转换。

### 3.3 压缩级别

```bash
$SAMTOOLS view -O pbgz,level=9 -o best.pbgz in.bam
$SAMTOOLS view -O pbgz,level=1 -o fast.pbgz in.bam
```

`level` 范围为 1–9。

> 注意：`samtools view -l` 是 **library 过滤**，不是压缩级别。压缩级别写在
> `-O pbgz,level=N` 里。

### 3.4 排序并写 pbgz

```bash
$SAMTOOLS sort -O pbgz -o sorted.pbgz in.bam
```

建索引要求输入坐标有序。最稳妥的流程是：

```bash
$SAMTOOLS sort -O pbgz -o sorted.pbgz in.bam
$SAMTOOLS index sorted.pbgz
```

### 3.5 合并

```bash
$SAMTOOLS merge -O pbgz -o merged.pbgz a.bam b.bam
$SAMTOOLS merge -O pbgz -o merged.pbgz a.pbgz b.pbgz
```

### 3.6 线程和参考

```bash
# 压缩线程
$SAMTOOLS view -@ 8 -O pbgz -o out.pbgz in.bam

# 带参考压缩/读取
$SAMTOOLS view -@ 8 -T ref.fa -O pbgz -o out.pbgz in.bam
$SAMTOOLS view -T ref.fa out.pbgz

# 压缩时直接生成索引
$SAMTOOLS view --write-index -O pbgz -o out.pbgz in.bam
```

`-T ref.fa` 对使用参考编码的 pbgz 是必需的；如果文件不依赖外部参考，可以省略。

`-@` 对 pbgz 压缩和解压都生效。samtools 通常在读完 header 后才设置线程池，
pbgz reader 会缓存 header、从第一个块重新启动并跳过 header，因此文件输入仍可使用
`-@ N`；stdin/不可 seek 的管道无法回退，保持单线程。该重启只允许在尚未读取
记录时发生（通常是刚读完 header），开始输出记录后再改线程会返回 `PBGZ_ERR_STATE`。

## 4. 读 pbgz

```bash
# SAM 文本
$SAMTOOLS view out.pbgz

# BAM
$SAMTOOLS view -b -o out.bam out.pbgz

# 只输出 header
$SAMTOOLS view -H out.pbgz

# 计数
$SAMTOOLS view -c out.pbgz

# 只输出匹配条件的记录
$SAMTOOLS view -q 30 -f 2 out.pbgz

# 按 BED 过滤
$SAMTOOLS view -L regions.bed out.pbgz

# 多区间
$SAMTOOLS view -M out.pbgz chr1:1-1000 chr1:5000-6000

# 区间文件
$SAMTOOLS view --region-file regions.txt out.pbgz
```

## 5. 索引与区域查询

```bash
$SAMTOOLS index out.pbgz
```

生成：

```text
out.pbgz.pbgzi          # 块级索引
out.pbgz.pbgzi.stats    # idxstats 计数 sidecar
```

区域查询：

```bash
$SAMTOOLS view out.pbgz chr1:1000-2000
```

实现方式：

- 通过 `.pbgzi` 定位到可能覆盖目标区域的块；
- 在块内解码并过滤记录；
- 结果与 BAM 索引查询一致，但定位粒度是 pbgz 块，不是逐记录。

`-M` 多区间目前会先 seek 到最小区域，再对后续区域做过滤/去重。

### 索引统计

```bash
$SAMTOOLS idxstats out.pbgz
```

输出与 BAM 的 `idxstats` 一致，例如：

```text
chr1    1000    2    0
*       0       0    1
```

新索引会直接读取 `.pbgzi.stats`；旧索引没有 sidecar 时会自动回退到扫描。

如果 `idxstats` 出现全 0 或与预期不符，重新执行：

```bash
$SAMTOOLS index out.pbgz
```

## 6. 压缩统计（pbgz stats / pbgz-size）

`pbgz stats` 读取 pbgz 容器元数据，按**数据系列/字段**汇总压缩前大小、压缩后大小、
压缩率和编码器。它不解码 SAM/FASTQ 记录，输出形式对标 `samtools cram-size`。

### 6.1 pbgz CLI

```bash
pbgz stats file.pbgz
pbgz stats file.pbgz -v
pbgz stats file.pbgz --blocks
pbgz stats file.pbgz -o stats.txt
```

默认输出按数据系列汇总：

```text
#   Content_ID  Uncomp.size    Comp.size   Ratio Method               Data_series   SAM_FIELD
BLOCK    CORE           48           55  114.58% coder_bwt_cm         CORE
BLOCK    FLAG         4000          120    3.00% coder_bwt_cm         FLAG          FLAG
BLOCK    QNAME       12000         1800   15.00% coder_affix_match    QNAME         QNAME
BLOCK    POS          8000          200    2.50% coder_bwt_cm         POS           POS
...
```

`-v` 按编码方法展开。同一个数据系列可能由多个编码器组成，`-v` 会为每个编码器
单独输出一行：

```text
BLOCK    SEQ          5000         600  12.00% coder_bwt_cm         SEQ           SEQ
BLOCK    SEQ          5000         700  14.00% coder_arith          SEQ           SEQ
```

`-B/--blocks` 保留块级视图，用于定位具体块：

```text
file      : sample.pbgz
version   : 2.2.0
writer    : pbgz_writer_v2.2.0
block_size: 262144
src_type  : SAM
file_size : 5195

 pkg  block  type            records        src        dst       meta      block  dst/src%  coders
   0      0  header                2         48         55        226        309   114.58  coder_bwt_cm
   0      1  sam               10000     487784       1640        721       2389     0.34  coder_affix_match,coder_arith,coder_bwt_cm,coder_fc,coder_qual
...
```

`--blocks` 与 `-v` 组合时，会展开每个字段/流的明细。

列说明：

| 列 | 含义 |
|---|---|
| `Content_ID` | 数据系列名称，例如 `CORE`、`QNAME`、`FLAG`、`SEQ`、`QUAL` |
| `Uncomp.size` | 该数据系列压缩前大小 |
| `Comp.size` | 压缩后大小 |
| `Ratio` | `Comp.size / Uncomp.size * 100%` |
| `Method` | 编码器名称；多个编码器用逗号分隔 |
| `Data_series` | 数据系列名 |
| `SAM_FIELD` | 对应的 SAM 字段名（非 SAM 数据可为空或同系列名） |

输出末尾的汇总：

```text
Number of packages  %18d
Number of blocks    %18llu
Number of records   %18llu
Total file size     %18llu
Format overhead size %17llu
```

- `packages`：拼接 pbgz 包数量；
- `blocks`：数据块数量；
- `records`：SAM/BAM/FASTQ 记录数（不含 header 行）；
- `Format overhead`：文件总大小减去压缩数据大小，包含块元数据、容器头、checksum 等。

FASTQ pbgz（`FASTQ_GEN2` / `FASTQ_GEN3`，以及源文件为 `.fastq.gz` 的 gzip 变体）
默认汇总会显示：

```text
#   Content_ID  Uncomp.size    Comp.size   Ratio Method               Data_series   SAM_FIELD
BLOCK     BASE           20           29  145.00% coder_bwt_cm         BASE         BASE
BLOCK       ID            8           23  287.50% coder_bwt_cm         ID           ID
BLOCK  QUALITY           28           31  110.71% coder_bwt_cm,coder_qual QUALITY      QUALITY
```

- `ID`：read name；
- `BASE`：序列；
- `QUALITY`：质量值；
- `COMMENT`：FASTQ `+` 行注释（如果有）；
- `records` 按 read 数统计，不按 FASTQ 四行文本数统计；
- `-B` 的块级视图会显示 `type = fastq_gen2` / `fastq_gen3`；`-v` 会展开到对应 coder。

### 6.2 samtools 集成

支持 pbgz 的 samtools 通过 `pbgz-size` 子命令提供相同统计：

```bash
$SAMTOOLS pbgz-size out.pbgz
$SAMTOOLS pbgz-size -v out.pbgz
$SAMTOOLS pbgz-size -B out.pbgz
$SAMTOOLS pbgz-size -o stats.txt out.pbgz
```

`samtools pbgz-size` 的输出与 `pbgz stats` 一致。`-B/--blocks` 显示逐块视图；
不加 `-B` 时按数据系列汇总。`samtools cram-size` 只用于 CRAM，对 pbgz 会提示
改用 `samtools pbgz-size`。

统计只读取容器元数据，不解码记录；因此输入必须是可 seek 的文件，
不支持从 stdin 读取（`samtools pbgz-size -` 会报错）。

### 6.3 与 `samtools cram-size` 的对应关系

| `samtools cram-size` | `pbgz stats` / `samtools pbgz-size` |
|---|---|
| `Content_ID` / CRAM data series | pbgz 字段/流名称 |
| `Uncomp.size` / `Comp.size` | 相同 |
| `Ratio` | 相同 |
| `Method` | pbgz coder 名称 |
| `Data_series` / `SAM_FIELD` | pbgz 数据系列 / SAM 字段 |
| container/slice 汇总 | package/block 汇总 |
| `-v` 分编码方式展开 | `-v` 分 coder 展开 |
| `-o out.size` | `-o out.txt` |
| 直接读 CRAM | 直接读 pbgz |

pbgz 没有 CRAM 的 container/slice/content-id 数字体系，因此使用字段/流名称作为
`Content_ID`；`--blocks` 保留 pbgz 的块级视角。

### 6.4 限制

- 需要常规可 seek 的 pbgz 文件，不支持 stdin。
- 只读容器元数据，不解码记录，因此不提供 GC、插入片段、覆盖度等比对统计；
  这些请使用 `samtools stats file.pbgz`。
- 旧文件元数据字段不全时，部分 `src` / `Method` 可能显示为 0 或 `-`。
- 文件损坏或不是 pbgz 时返回非 0。

### 6.5 QUAL prior 与压缩率

当 QUAL 数据系列选择 `coder_fcv2` 时，pbgz 可以额外写一个 `qual_prior` 辅助块。
它是 fcv2 的上下文模型快照（bzip2 压缩，约 250–430 KB），让每个 QUAL 块从“热”模型
开始编码，省掉块首的自适应成本；没有它时每个块都从冷启动开始。

是否值得写，按 QUAL 总体积判断：

```text
已知输入大小（pbgz CLI 读文件）
  QUAL 采样占比 × 解压后输入大小 >= 150 MiB  →  写 prior

输入大小未知（stdin、samtools 桥接）
  先正常压缩；观察到的 QUAL 体积达到阈值后
  才训练并发布 prior，之前的块保持无 prior
  到 EOF 仍未达到  →  不写
```

几个直接后果：

- **小文件不会为了 prior 多付几百 KB**。例如 57 MB 的 `con_sorted.bam`，QUAL 约
  90 MB，低于阈值，pbgz CLI 和 samtools 都不写 prior。
- **BAM/BGZF 使用解压后大小估算**。输入文件的“大小”不等于采样单位：pbgz 先读
  BGZF member 头（默认采样 4 MB）推算整体解压后大小，再乘 QUAL 占比。
- **samtools 写出的 pbgz 可能带“半途出现”的 prior 块**。用 `pbgz stats --blocks`
  可以看到 `qual_prior` 出现在第 1 个数据块之后。这不影响兼容性：每个 QUAL 流自己
  的元数据会记录是否引用该 prior，解码器逐流判断。
- `qual_prior` 只对 `coder_fcv2` 有意义；如果最终 QUAL 选择 `coder_qcm` /
  `coder_qual`，不会写该块。
- 阈值可通过环境变量 `PBGZ_QUAL_PRIOR_MIN_BYTES` 覆盖，主要用于实验和测试；
  默认 150 MiB，一般不需要修改。

## 7. 常用子命令

```bash
$SAMTOOLS flagstat out.pbgz
$SAMTOOLS stats out.pbgz
$SAMTOOLS quickcheck out.pbgz
$SAMTOOLS depth out.pbgz
$SAMTOOLS coverage out.pbgz
$SAMTOOLS mpileup out.pbgz
$SAMTOOLS fastq -0 reads.fq out.pbgz
$SAMTOOLS fasta -0 reads.fa out.pbgz
$SAMTOOLS bedcov regions.bed out.pbgz
$SAMTOOLS calmd out.pbgz ref.fa > calmd.sam
```

`fixmate`、`sort`、`markdup` 等按记录处理的命令也可以组合使用：

```bash
$SAMTOOLS fixmate -O pbgz pairs.pbgz fixed.pbgz
$SAMTOOLS sort -O pbgz -o coord.pbgz fixed.pbgz
$SAMTOOLS markdup -O pbgz coord.pbgz marked.pbgz
```

## 8. reheader

```bash
$SAMTOOLS reheader new.header.sam in.pbgz > out.pbgz
```

带外部参考：

```bash
$SAMTOOLS reheader -T ref.fa new.header.sam in.pbgz > out.pbgz
```

通过外部命令修改 header：

```bash
# 追加一行 @CO；参考名保持不变
$SAMTOOLS reheader -c 'cat; printf "@CO\tchanged\n"' in.pbgz > out.pbgz
```

规则：

- 采用记录级重编码，输出为 archive 模式；
- 新 header 必须包含旧 header 的所有参考名，允许新增参考；
- `@SQ` 顺序可以变化，会按参考名重新映射 tid；
- `-i/--in-place` 不支持；
- `-P/--no-PG` 可用；
- 需要外部参考时用 `-T ref.fa`。

## 9. cat

```bash
$SAMTOOLS cat -o combined.pbgz a.pbgz b.pbgz
```

规则：

- 做原生 byte 级拼接，不重新压缩；
- 所有输入的 header 必须一致（忽略 `@PG`/`@CO`，`@SQ` 顺序也要一致）；
- 输出 header 取第一个文件，且不会新增 `@PG`；
- header 不一致时直接报错，建议改用 `samtools merge`；
- 不支持 stdin 输入，也不支持 `-r/-p/-q/-f`。

## 10. quickcheck 与 EOF

```bash
$SAMTOOLS quickcheck out.pbgz
```

新写出的 pbgz 会在末尾写 `pbgz_end` 动态 meta 锚点，`quickcheck` 可以检测截断。

- 新文件：能检测缺失/截断的 EOF；
- 旧 pbgz：没有锚点时返回“cannot be checked”，退出码仍为 0；
- 拼接包：会逐个包检查动态 meta 是否精确结束在下一个包或 EOF。

## 11. stdin / stdout

```bash
# stdin 是普通文件（可 seek）时可以读
$SAMTOOLS view -c - < in.pbgz

# 写到 stdout / 管道
# pbgz writer 会先在 TMPDIR 落临时文件，close 时复制到目标流
$SAMTOOLS view -O pbgz -o - in.bam > out.pbgz
```

说明：

- 输出到 stdout/管道时，pbgz writer 会先在 `TMPDIR`（默认 `/tmp`）写临时文件，
  close 时再复制到目标流；需要预留与输出等量的临时空间。
- pbgz **输入**需要可 seek；`cat in.pbgz | samtools view -` 这类非 seekable 管道
  目前不支持，请改用文件或 `samtools view - < in.pbgz`。
- 区域查询和索引需要可 seek 的文件。

## 12. 与 pbgz CLI 互通

```bash
# samtools 写，pbgz CLI 读
$SAMTOOLS view -O pbgz -o st.pbgz in.bam
pbgz decompress st.pbgz -o roundtrip.sam

# pbgz CLI 写，samtools 读
pbgz compress in.bam -o cli.pbgz
$SAMTOOLS view cli.pbgz

# 查看 pbgz 每个块的压缩统计
pbgz stats out.pbgz
pbgz stats out.pbgz -v

# fast 模式互通
$SAMTOOLS view -O pbgz,mode=fast -o fast.pbgz in.bam
$SAMTOOLS view fast.pbgz
```

pbgz CLI 的常用参数：

```bash
pbgz compress in.sam -o out.pbgz
pbgz compress in.bam -r ref.fa -o out.pbgz
pbgz decompress out.pbgz -o out.sam
pbgz decompress out.pbgz -b -o out.bam
pbgz decompress out.pbgz -r ref.fa -o out.sam

# 每个块的压缩前/后大小、编码器
pbgz stats out.pbgz
pbgz stats out.pbgz -v
```

`pbgz stats` 的列定义见第 6 节。

## 13. 校验和排查

### 13.1 校验记录一致性

```bash
$SAMTOOLS view in.bam > a.sam
$SAMTOOLS view out.pbgz > b.sam
diff <(grep -v '^@PG' a.sam) <(grep -v '^@PG' b.sam)
```

### 13.2 检查文件

```bash
$SAMTOOLS quickcheck -v -v -v out.pbgz
```

### 13.3 常见问题

**`samtools: error reading file "x.pbgz"`**

- 确认使用的是本仓库构建的 samtools，而不是系统原版；
- 确认文件以 `PBGZ` magic 开头；
- 检查文件是否截断：`samtools quickcheck`。

**`index` 失败**

- 输入必须按坐标排序；
- 先执行：

```bash
$SAMTOOLS sort -O pbgz -o sorted.pbgz in.bam
$SAMTOOLS index sorted.pbgz
```

**`idxstats` 全是 0**

- 旧索引没有 `.pbgzi.stats`；
- 重新执行 `samtools index`。

**`reheader` 报 reference 缺失**

- 新 header 必须保留旧 header 的所有参考名；
- 需要外部参考时加 `-T ref.fa`。

**`cat` 报 header 不一致**

- 使用 `samtools merge`，不要把 header 不同的文件直接 `cat`。

**`Illegal seek`**

- 通常是旧二进制或旧补丁；
- 重新运行 `build-samtools-pbgz.sh`；
- 输出到管道时新版会使用 `TMPDIR` 临时文件。

## 14. 当前限制

- `samtools cat` 不合并 header，只接受一致 header；
- `samtools reheader -i` 不支持 pbgz；
- 旧 pbgz 的 `quickcheck` 只能返回“无法检查”；
- `-M` 多区间是“最小区域 seek + 过滤/去重”，不是多块并行 seek；
- 区域查询是块级定位，块内仍需解码过滤；
- 依赖 BAM/CRAM 内部结构的特殊子命令可能不支持；常规走
  `sam_read1`/`sam_write1` 的命令可用；
- 打补丁后的 samtools 构建硬依赖 libpbgz，没有 `--disable-pbgz` 开关。
