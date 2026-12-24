# PBGZ 与 samtools / htslib 的适配说明

> 状态：已完成并通过互操作/回归验证。
> 代码基线：pbgz `f786e80` + 工作区改动；支持 samtools / htslib **1.23.1、1.24.1、1.25**，构建时按版本选择补丁。
> 目标：`samtools` 能像读写 CRAM 一样直接读写 `.pbgz`，且与 pbgz CLI 双向互通。

本文说明适配的**分层、调用链、格式接入点、读写路径、线程/参考/索引/QUAL 处理**，
以及构建方式和当前限制。

---

## 1. 设计目标与边界

### 1.1 目标

1. `samtools view/flagstat/quickcheck/sort/merge/markdup/...` 可直接读 `.pbgz`。
2. `samtools view -O pbgz`、`sort -O pbgz` 等可直接写 `.pbgz`。
3. `samtools index` 生成 `.pbgzi`，支持 `view file.pbgz chr:beg-end` 与多区间。
4. **单一格式实现**：pbgz 容器、块、coder、actuator 只有一套；samtools 侧只做
   “记录 ↔ 块”的适配，不复制格式代码。
5. **双向互通**：samtools 写的 pbgz 能被 pbgz CLI 读，反之亦然；不要求逐字节相同。

### 1.2 非目标

- 不把 pbgz 改写成 CRAM codec 插件。
- 不让 samtools 支持 FASTQ/BINARY 的 pbgz（仍是 pbgz CLI 能力）。
- 不修改 `sam_view.c` 来适配 pbgz。
- 不要求同一输入生成逐字节相同的 pbgz（header `@PG`、块并发顺序、QUAL prior
  发布位置都可能不同）。

### 1.3 关键约束

- **依赖方向单向**：`samtools → htslib → libpbgz_hts → libpbgz`。
- pbgz 核心库不依赖 htslib 的格式层。
- 库模式下 pbgz 内部错误必须返回错误码，不能 `_Exit`、不能打印 CLI banner。

---

## 2. 分层与调用链

```
┌──────────────────────────────────────────────────────────────┐
│ samtools 命令层                                               │
│  view / sort / merge / index / idxstats / cat / reheader ...  │
│  （sam_view.c 未改；新增 pbgz-size 子命令）                    │
└───────────────────────────┬──────────────────────────────────┘
                            │ sam_hdr_read/write, sam_read1/write1,
                            │ sam_index_build3, sam_itr_*
┌───────────────────────────▼──────────────────────────────────┐
│ htslib（打补丁）                                               │
│  hts.c : 格式探测/打开/关闭/flush/EOF/线程/参考/选项           │
│  sam.c : header、read1/write1、index、iterator 的 pbgz 分支    │
└───────────────────────────┬──────────────────────────────────┘
                            │ C 调用（静态链接）
┌───────────────────────────▼──────────────────────────────────┐
│ pbgz_glue.c（编进 htslib）                                     │
│  hFILE* ⇄ pbgz_io；选项映射；区域过滤；索引/统计桥             │
└───────────────────────────┬──────────────────────────────────┘
                            │ pbgz C ABI
┌───────────────────────────▼──────────────────────────────────┐
│ libpbgz_hts（pbgz_hts.cpp）                                    │
│  sam_hdr_t ⇄ header；bam1_t ⇄ BAM 记录/SAM 行                  │
└───────────────────────────┬──────────────────────────────────┘
                            │ pbgz_session / pbgz_io
┌───────────────────────────▼──────────────────────────────────┐
│ libpbgz 核心                                                  │
│  CompressEngine / DecompressEngine                            │
│  BlockReader/Writer、Actuator、CodecSelector、coder、Reference │
└──────────────────────────────────────────────────────────────┘
```

这里**没有运行时驱动注册表**。htslib 的 `hts.c/sam.c` 直接调用 `pbgz_glue_*`；
`pbgz_glue.c` 又被编译进 `libhts.a`，最终和 `libpbgz_*` 静态链接在一起。
`samtools` 不需要调用任何注册函数。

主要代码位置：

| 层 | 文件 |
|---|---|
| htslib 格式/索引分支 | `integration/htslib-pbgz/patches/<version>/htslib-pbgz.patch` |
| samtools 命令层 | `integration/htslib-pbgz/patches/<version>/samtools-pbgz.patch` |
| hFILE 桥与区域过滤 | `integration/htslib-pbgz/pbgz_glue.c` / `.h` |
| htslib 记录桥 | `src/hts/pbgz_hts.cpp`、`include/pbgz/pbgz_hts.h` |
| C ABI 与会话 | `include/pbgz/pbgz.h`、`src/api/pbgz_session.cpp` |
| 引擎 | `src/compress_engine.*`、`src/decompress_engine.*` |
| BGZF 并行 | `src/bgzf_parallel.h`、`src/block_wrapper.*` |
| 构建 | `integration/htslib-pbgz/build-samtools-pbgz.sh` |

---

## 3. htslib 侧的格式接入

### 3.1 格式标识与探测

`htslib/htslib/hts.h` 的 `htsExactFormat` 末尾新增：

```c
pbgz
```

`hts.c` 中：

- `hts_detect_format2()`：文件头 `PBGZ` → `format = pbgz`，
  `compression = custom`，版本从第 5/6 字节取 major/minor。
- `format_category()`：`pbgz` 归入 `sequence_data`。
- `hts_format_file_extension()`：`.pbgz`。
- `hts_parse_format()`：支持 `-O pbgz`。
- `sam_open_mode()` / `sam_open_mode_opts()`：`format=pbgz` 时 mode 字符为 `P`。
- fast 模式：`-O pbgz,mode=fast` 在打开前解析成 `HTS_OPT_PBGZ_FAST`，并在
  mode 字符后追加 `Q`（`PQ`）；`hts_hopen` 看到 `Q` 才把 writer 设为 fast。

### 3.2 打开、关闭、flush、EOF

`hts_hopen()` 新增 `case pbgz`：

```c
fp->fp.hfile = hfile;
fp->state = fp->is_write
    ? pbgz_glue_writer_open(hfile, fn, level, 1, strchr(simple_mode, 'Q') != NULL)
    : pbgz_glue_reader_open(hfile, fn);
```

- **输出可 seek 性**：pbgz 在 close 时要回填动态 meta 偏移，因此 writer 需要可 seek。
  `pbgz_glue_writer_open()` 会探测 `hseek`；如果目标是 stdout/管道，就先落到
  `TMPDIR/pbgz-XXXXXX` 临时文件，close 时再整体拷贝到原 sink。
- `hts_close()`：`pbgz_glue_writer_close/reader_close`，再 `hclose` hFILE。
- `hts_flush()`：writer 调用 `pbgz_glue_writer_flush()`，在完整行/块边界切块。
- `hts_check_EOF()`：`pbgz_check_EOF()` 从偏移 0 逐个 package 检查：
  `PBGZ` magic → header 中的 dynamic-meta 偏移 → 动态 meta 的 magic/length →
  package 结束位置必须正好落在下一个 `PBGZ` 或 EOF。这样能识别截断/拼接损坏。
- `hts_hfile()` 返回底层 hFILE。

### 3.3 读路径

```
hFILE .pbgz
  → pbgz_glue_reader_open
  → pbgz_hts_reader_open
  → pbgz_reader_open（DecompressEngine + 有界队列）
  → 结构化 BAM 块直接还原为原生 BAM header/记录字节流
  → pbgz_reader_bam_header / pbgz_reader_read_bam
  → pbgz_glue_reader_read（区域过滤）
  → 直接填充 bam1_t
```

细节：

- 读侧使用 **raw BAM API**，不再把 BAM 转成 SAM 文本，也不再用 `sam_parse1()`：
  `pbgz_reader_bam_header()` 返回原生 BAM header 字节（`"BAM\1" + text + refs`），
  `pbgz_reader_read_bam()` 返回单条原生 BAM 记录（不含前导 `block_size`）。
- `pbgz_hts_reader_header()` 从原生 BAM header 构造 `sam_hdr_t`：解析 header 文本，
  并把 BAM 参考列表中缺少 `@SQ` 的参考补进 header。空 header 返回 `sam_hdr_init()`。
- `pbgz_hts_reader_read()` 解析原生 BAM 记录的核心字段、CIGAR、4-bit SEQ、原始 phred
  QUAL 和 aux，调用 `bam_set1()` 填入 `bam1_t` 后直接追加原始 aux 字节；QUAL 的
  Phred 9 与缺失 `0xFF` 按 BAM 原生字节无损保留，不需要额外标记。
- `sam_read1()` → `pbgz_glue_reader_read()`；返回映射：
  pbgz `1` → htslib 记录；pbgz `0` → htslib `-1`（EOF）；pbgz `<0` → `-2`。
- archive/fast 两种 pbgz 都包含结构化 BAM 块，读路径统一，适配层不需要区分模式；
  由 SAM 压缩得到的 archive 也在 `DecompressEngine` 内按需转换成 BAM 字节流。
- concatenated pbgz：每个 package 自带 header 块。引擎在读取/seek 时处理 package
  边界，适配层只看到连续的 BAM header/记录流。
- **区域过滤**：`pbgz_glue_reader_seek()` 把 htslib 的 0-based 坐标转成 pbgz 索引的
  1-based 起点；`pbgz_glue_reader_read()` 过滤 `tid/pos/end`，支持单区间和多区间
  （`n_regions`，按 tid/pos 与 `bam_endpos` 判断）。

### 3.4 写路径

```
sam_hdr_write(h)
  → pbgz_hts_writer_header
  → makeBamHeader("BAM\1" + text + n_ref/name/len)
  → pbgz_writer_bam_header

sam_write1(h, b)
  → appendBamRecord（去掉 l_extranul）
  → 64 KiB 批缓冲
  → pbgz_writer_write_bam_batch
  → BamBlockReader（raw BAM）
  → BamCodecActuator 直接解析/编码结构化 BAM 列 → N 个 coder
  → CompressEngine → PbgzBlockWriter
```

关键点：

- **写侧不把 BAM 转成 SAM**。`pbgz_hts_writer_header()` 直接生成原生 BAM header，
  `pbgz_hts_writer_write()` 把 `bam1_t` 直接序列化为 BAM 记录，批次通过
  `pbgz_writer_write_bam_batch()` 送入引擎；批缓冲默认 64 KiB，可用
  `PBGZ_BRIDGE_BATCH` 调整（0 = 逐条提交）。
- 当前引擎对 BAM 输入在 archive/fast 两种模式下都使用 `BamCodecActuator` 的
  结构化列路径，不再经过 BAM→SAM 文本中间层；两种模式只选择不同的编码档位。
- `pbgz_hts_writer_close()`：先 flush 剩余批，再 `pbgz_writer_close()`；容器 writer
  写动态 meta、参考 tail、索引。
- header 必须先于任何记录写入；重复 header 会失败。

### 3.5 线程模型

`samtools -@ N` 最终走 `hts_set_threads()` / `HTS_OPT_THREAD_POOL`。

**writer**：`pbgz_glue_writer_set_threads()` → `pbgz_session_set_threads()`。
writer 启动前设置即可：coder worker 数为 N；`-b` 输出时 BGZF deflate 池
`ceil(N/3)`。BAM 结构化列直接在 worker 上编码，没有 BAM→SAM render 池。

**reader**：samtools 在 `sam_hdr_read()` 之后才设置线程池，此时 pbgz reader 已用
1 个 worker 启动。`pbgz_session_set_threads()` 的处理：

- 如果输入可 seek、且还没有读取任何记录：缓存 header，从第一个块重新启动 reader，
  用新的线程数创建 decompressor；下一次读取跳过缓存 header，并保持 raw BAM 输出模式。
- 如果已经读过记录：返回 `PBGZ_ERR_STATE`，保持原线程数。
- 非 seekable 输入（stdin/管道）：返回 `PBGZ_ERR_STATE`。

这样不需要修改 `sam_view.c`，`-@16` 对文件输入能真正生效。

### 3.6 索引与区域查询

- `samtools index file.pbgz` → `sam_index_build3()` → `pbgz_glue_index_build()` →
  `IndexEngine` 扫描块，生成 `file.pbgz.pbgzi`。
- `samtools view --write-index`：`sam_idx_init()` →
  `pbgz_glue_writer_set_index()`，关闭时在 pbgz writer 内部完成索引。
- `sam_index_load()` 为 pbgz 分配 `hts_pbgz_idx_t`，`fmt = HTS_FMT_PBGZI`，
  保存 reader state；`hts_idx_destroy()` 单独释放 wrapper（reader 归 htsFile 所有）。
- `sam_itr_queryi()` / `sam_itr_regarray()` / `sam_itr_regions()` 走
  `pbgz_itr_query`；实际 seek 由 glue 调用 `pbgz_reader_seek()`。索引里的坐标是
  1-based，htslib 是 0-based，glue 做 `beg + 1`。
- `samtools idxstats`：`hts_idx_get_stat()` 读 `<index>.stats` sidecar（每参考
  mapped/unmapped + `*`）；旧索引没有 sidecar 时，`bam_index.c` 回退到扫描。
- `sam_utils.c` 的索引后缀映射新增 `pbgz → pbgzi`。

### 3.7 参考基因（`-T`）

- `samtools view -T ref.fa` 会走到 `hts_set_fai_filename()`（input 和 output 各一次）。
  htslib 补丁在该函数里把参考传给 `pbgz_glue_*_set_reference()`。
- **注意**：上游 CRAM 分支没有花括号。补丁里的 pbgz 分支必须写成独立的 `if`，
  不能写 `else if`；否则会绑定到内层 `if`，pbgz 永远收不到参考（`-T` 静默失效）。
  这一点已经修复并验证。
- glue 会把 samtools 传来的 `.fai` 后缀去掉，得到 FASTA 路径。
- 桥接层的 pbgz writer 使用**外部参考**（`embed_ref=0`），不把参考打包进 pbgz；
  header/meta 记录 `refe`（FASTA 名/长度/校验和），解码时必须提供同一个 `-T`。
- 库模式下 `inputFile` 是输出 `.pbgz`，不能用它探测源类型；`initReference()`
  优先用 `srcFileType`（桥接写侧为 BAM），选择 `makeSquashIndex()`，避免每个文件
  重建完整索引。
- `embed_ref=1` 是 pbgz C ABI 的能力；当前 htslib 桥接没有通过 `-O` 暴露该选项，
  samtools 侧固定走外部参考。

### 3.8 QUAL prior

QUAL 数据系列选择 `coder_fcv2` 时，pbgz 可以写一个 `qual_prior` 辅助块（fcv2 模型
快照，bzip2 压缩，约 250–430 KB）。它是固定成本，只有 QUAL 总量足够大才划算。

- **输入大小已知**（pbgz CLI 读普通文件）：`PathUtil::estimateGzUncompressedSize()`
  采样文件头部 4 MB 的 BGZF member 头，用 `ΣISIZE/Σ压缩长度` 推算整体解压后大小；
  估算 QUAL 总量 ≥ 150 MiB 时在第一个数据块前写 prior。
  BAM/BGZF 的 `getFileSize()` 是压缩后大小，不能直接用于估算；普通文本文件仍用文件
  大小，单成员 gzip 用 trailer ISIZE。
- **输入大小未知**（samtools 桥接、stdin）：先正常压缩，按已见块累计 QUAL 体积；
  达到阈值后才训练并发布 prior。已经编码的块不带 `prior`，之后的块才带；
  每个 QUAL 流独立在 meta 里记录偏移，所以同一文件可以混合两种流。
- EOF 仍未达到阈值：丢弃样本，不写 `qual_prior`，避免小文件支付固定成本。
- 只有最终 QUAL coder 仍是 `coder_fcv2` 才发布；被二次确认换成 QCM/QUAL 时丢弃。
- fast 模式的 BAM QUAL 固定选择 RANS，不训练/发布 prior。
- 发布顺序：先写 blob，再 release 偏移；读取侧先 acquire 偏移再取 blob。
- 阈值可用 `PBGZ_QUAL_PRIOR_MIN_BYTES` 覆盖（实验/测试用）。
- 截止目前，samtools 写出的 pbgz 可能包含“文件中间才出现”的 `qual_prior` 块，
  这是合法布局，`pbgz stats --blocks` 能看到。

### 3.9 BGZF 输出与 libdeflate

“解压成 BAM”有两条 BGZF 写路径：

1. **pbgz CLI `decompress -b`**：`BamWriter::bgzfCompressBlock()`，原来用 zlib
   `deflateInit2/deflate`，现在用 `libdeflate_alloc_compressor(6)` +
   `libdeflate_deflate_compress()`；每个 worker 线程复用一个 compressor。
2. **samtools `view -b`**：内置 htslib 在构建时用 `--with-libdeflate` 重新配置，
   `HAVE_LIBDEFLATE=1`，htslib 的 BGZF writer 也走 libdeflate。

BGZF 头、trailer、crc32、块边界不变；输出 BAM 内容不变，大小可能有 <1% 的差异。
实测 BGZF 写入约快 3–25%（小文件提升明显，大文件解压本身占主导）。

---

## 4. pbgz 侧库化

### 4.1 C ABI

`include/pbgz/pbgz.h` 提供不依赖 htslib 的 C 接口：

```c
typedef struct pbgz_io { void *ctx; read/write/seek/tell/flush/close; } pbgz_io;

typedef struct pbgz_options {
    mode; level; threads; embed_ref; write_index; src_file_type;
    log_level; quiet; block_size; reference; ni; filename; index_path;
} pbgz_options;

pbgz_session *pbgz_reader_open(const pbgz_io *, const pbgz_options *);
pbgz_session *pbgz_writer_open(const pbgz_io *, const pbgz_options *);

int pbgz_reader_header(...);      /* SAM header 文本（兼容接口） */
int pbgz_reader_read(...);        /* 一行 SAM，1/0/<0（兼容接口） */
int pbgz_reader_bam_header(...);  /* raw BAM header（适配层使用） */
int pbgz_reader_read_bam(...);    /* 单条 raw BAM 记录，1/0/<0（适配层使用） */
int pbgz_reader_seek(...);        /* 按 tid/beg/end 定位块 */

int pbgz_writer_header(...);      /* SAM header 文本 */
int pbgz_writer_write(...);       /* SAM 行 */
int pbgz_writer_bam_header(...);  /* raw BAM header */
int pbgz_writer_write_bam(...);   /* 单条 raw BAM 记录 */
int pbgz_writer_write_bam_batch(...); /* [LE32 len][record] 序列 */

int pbgz_session_set_threads/level/reference(...);
int pbgz_writer_flush(...); int pbgz_writer_set_index(...);
int pbgz_reader_close/writer_close(...);

int pbgz_index_build(...);
int pbgz_index_read_stats(...);
```

设计原则：

- 不暴露 C++/STL/JsonCpp 类型；错误返回负数，`pbgz_last_error()` 取错误串。
- IO 用回调表；`seek/tell` 可以为 NULL（非 seekable）。
- options 在 open 时复制；字符串只需在调用期间有效。
- raw BAM 读/写 API 让调用方完全绕过 SAM 文本化；archive/fast（BAM 结构化列）
  都支持。原有 `pbgz_reader_header/read` 文本接口保留用于兼容和独立测试。

### 4.2 队列桥与会话

- `pbgz_writer_open()` 创建 `ByteQueue` + `QueueIOReader`，把 C API 推入的字节喂给
  `CompressEngine`；`pbgz_writer_write_bam_batch()` 直接把批数据放进队列。
- `pbgz_reader_open()` 创建 `ByteQueue` + `QueueIOWriter`。适配层通过 raw BAM API
  选择 BAM 输出模式：`DecompressEngine` 的 `rawBamOutput` 直接把原生 BAM header/记录
  字节流写入队列，会话按 BAM 记录边界拆出每条记录；原有文本接口仍选择 SAM 文本模式。
- 队列有界（64 MiB），满时阻塞，形成背压。
- 会话内部有独立 engine 线程；`init/start` 延迟到第一次 header/read/write，
  以便 `hts_set_threads/level/reference` 在启动前生效。
- `flush` 设置块边界；`close` 推 EOF、join、检查错误、写动态 meta/索引。
- 所有公开函数带参数检查；writer 关闭后重复 close 是幂等的。

### 4.3 引擎复用与上下文

- 记录切块、首块试压、QNAME/QUAL 二次确认、OPTION plan、参考编码、QUAL prior、
  异常流全部复用 `CompressEngine/DecompressEngine`。
- 原先的全局单例（`SamInfo`、`SamIndex`、`BlockPosition`、`PbgzManager` 统计）
  改为 `PbgzRuntimeContext`，由 engine 持有，线程通过 thread-local `pbgz_ctx`
  取；未设置时回退全局（兼容 UT/CLI）。
- 库模式（`libraryMode=true`）：不打开文件、不打印 banner、不 `_Exit`；
  错误返回给宿主。
- 输入类型用显式 `srcFileType`，不依赖输出文件名探测。

---

## 5. samtools 命令层

### 5.1 未修改的部分

`sam_view.c` **没有改**。`view` 的读写完全走 htslib 的 pbgz 分支；
`-@` 的 reader 重启由 pbgz C API 自己处理。

### 5.2 `samtools pbgz-size`

新增 `pbgz_size.c`，`bamtk.c` 注册子命令并加帮助文本：

```bash
samtools pbgz-size [-vB] [-o FILE] in.pbgz
```

- 只做参数解析和格式校验，实际统计调用 `pbgz_glue_stats()`（内部 `StatEngine`）。
- 输出与 `pbgz stats` 一致：按数据系列或按块显示 `Uncomp.size/Comp.size/Ratio/Method`。
- 需要可 seek 的文件；stdin 会报错。

### 5.3 索引

- `samtools index` 支持 `.pbgz`，生成 `.pbgzi`。
- `samtools view --write-index` 在写 pbgz 时同步建索引。
- `idxstats` 优先读 `.pbgzi.stats` sidecar；没有 sidecar 时退回扫描。
- `sam_utils.c` 增加 `.pbgzi` 后缀映射。

### 5.4 `samtools cat`

pbgz 容器支持拼接 package，`bam_cat.c` 新增 `pbgz_cat()`：

- 做字节级拼接，不重新压缩。
- 所有输入的 header 必须一致；比较时忽略 `@PG`/`@CO`，`@SQ` 顺序必须一致
  （tid 映射）。
- 输出 header 取第一个文件，不新增 `@PG`。
- 非 pbgz 输入会报错。

### 5.5 `samtools reheader`

`bam_reheader.c` 新增 `pbgz_reheader()`：

- 记录级重编码（不是字节级改 header），输出 archive 模式。
- 新 header 必须保留旧 header 的所有参考名，可以新增；`@SQ` 顺序可以变，按名字
  重新映射 tid。
- `-i/--in-place` 不支持；`-P/--no-PG` 可用；需要外部参考时用 `-T ref.fa`。

### 5.6 `samtools cram-size`

`cram_size.c` 检测到 pbgz 时提示：

```text
'x.pbgz' is a pbgz file; use 'samtools pbgz-size' instead
```

保持 `cram-size` 只处理 CRAM。

---

## 6. 构建与链接

`integration/htslib-pbgz/build-samtools-pbgz.sh`：

1. 构建 pbgz 的 `pbgz_core/pbgz_api/pbgz_hts`（CMake）；
2. 读取 `version.sh`，选择 `patches/<version>/`；把对应版本的 samtools 复制到 `WORK`；
3. 运行 samtools `./configure --with-htslib=htslib`；
4. 重新配置内置 htslib：`./configure --with-libdeflate`，并传入仓库自带的
   bzip2/libdeflate include/lib；
5. 应用该版本的 `htslib-pbgz.patch`、`samtools-pbgz.patch`，复制 `pbgz_glue.c/h`；
6. `make -C htslib lib-static`，再 `make samtools`；
7. 链接时用 `-Wl,--start-group ... -Wl,--end-group` 包住 htslib 与全部 pbgz 静态库，
   并补 `-lstdc++ -lcurl -lcrypto -llzma -ldeflate`。

如果 samtools 源码树没有 `htslib/`（samtools 与 htslib 分开发布的 tarball），脚本会用
`HTSLIB_SRC`，或查找同级的 `htslib-<version>/`。htslib 必须与 samtools 版本匹配，
补丁按对应版本的 htslib 源码生成。

输出：

```text
WORK/samtools
```

pbgz CLI 仍由仓库自己的 CMake 独立构建；samtools 只依赖 pbgz 的静态库。

---

## 7. 选项映射

| samtools | pbgz 侧 | 说明 |
|---|---|---|
| `-O pbgz` | `PBGZ_COMPRESS_MODE_ARCHIVE` | 默认 archive |
| `-O pbgz,mode=fast` | `PBGZ_COMPRESS_MODE_FAST` | 更快档位；BAM 仍走结构化列，压缩率略低 |
| `-O pbgz,level=N` / `-1` | `compressLevel` | 1–9 |
| `-@ N` | `threads` | writer 直接设置；reader 可重启生效 |
| `-T ref.fa` | `referenceGenic` | 外部参考，不打包；读时同样需要 |
| `--write-index` | `isMakeIndex` | 关闭时生成 `.pbgzi` |
| `-O pbgz,mode=fast` + `-T` | fast 仍使用参考编码 | fast 的 QUAL 固定使用 RANS，不训练 prior |
| — | `embed_ref=1` | C ABI 能力，当前 htslib 桥接未通过 `-O` 暴露 |
| `PBGZ_BRIDGE_BATCH` | 批大小 | 默认 64 KiB，0=逐条 |
| `PBGZ_QUAL_PRIOR_MIN_BYTES` | prior 阈值 | 默认 150 MiB，实验/测试用 |

---

## 8. 格式兼容性规则

### 8.1 容器布局（适配层依赖的部分）

```text
[package 0]
  file header        "PBGZ" + version + dynamic-meta offset
  base file meta     block size / src type / refe / writer 等
  data blocks        header / bam / sam / fastq / aux（qual_prior、refe_gene ...）
  dynamic meta       运行时信息（qual_prior 偏移、索引等）
[package 1]
  ...               可直接拼接
```

- `PBGZ` magic、版本、动态 meta 偏移是 htslib 探测和 EOF 检查的锚点。
- 每个 package 自包含；`samtools cat` 做字节级拼接。
- 块类型、coder、meta 字段与 pbgz CLI 完全一致，samtools 不引入私有块。

### 8.2 兼容性规则

- 同一套 `PBGZ` 容器、块类型、coder/actuator；samtools 不引入私有块。
- pbgz CLI 与 samtools 生成的文件**不保证逐字节相同**，但可互相读取：
  - header 可能多一条 `@PG`；
  - 块并发/批处理可能改变 block 元数据；
  - `qual_prior` 可能在文件开头或中间；
  - 参考默认不打包，读时必须提供同一参考。
- package 可以拼接；每个 package 自带 header 块，读取时跳过后续 header。
- EOF 通过逐 package 的 dynamic-meta 锚点检查，能发现截断/拼接损坏。
- 索引按参考名映射 tid，不依赖 htslib/pbgz 的 tid 数字恰好一致。
- 参考文件必须与写入时一致（meta 里有 FASTA 名/长度/校验和）；不一致时解码报错。

---

## 9. 限制与注意事项

- pbgz 输入需要可 seek 的数据源：
  - `samtools view file.pbgz`、`samtools view - < file.pbgz`（stdin 是普通文件）可用；
  - `cat file.pbgz | samtools view -`（非 seekable 管道）目前不支持；
  - 输出到 stdout/管道可用（writer 先落临时文件，close 时拷贝）。
- fast 模式复用参考编码；其 QUAL 固定使用 RANS，不写 QUAL prior。
- `samtools index` 要求坐标有序。
- `samtools reheader -i` 不支持 pbgz。
- `samtools cat` 要求所有输入 header 一致（忽略 `@PG/@CO`，`@SQ` 顺序一致）。
- `samtools pbgz-size` 只读容器元数据，需要可 seek 文件。
- archive 模式从结构化 BAM 列采样并训练 QUAL prior；fast 模式不写 prior。
- 外部参考文件缺失/不匹配时，解码会失败；这是有意的（避免错误解出 SEQ）。
- `-T` 对 pbgz 必须走 `hts_set_fai_filename` 的独立 `if` 分支，见 §3.7。
- 小文件写 prior 不划算；桥接层在输入大小未知时采用延迟发布，属于启发式。
- 压缩率/大小不是逐字节稳定：块并发、prior 发布位置、header `@PG` 都会影响。

---

## 10. 验证与性能

### 10.1 互操作

- `samtools` 写的 pbgz → pbgz CLI `decompress`：checksum 一致。
- pbgz CLI 写的 pbgz → `samtools view`：checksum 一致。
- BAM/CRAM/SAM、archive/fast、`-T`、`-@16`、`--write-index`、`cat`、`reheader`、
  `quickcheck` 均已验证。
- 54 个 BAM 回归（仅 samtools，`-@16`）：53 通过，1 个源文件 BGZF 损坏。
- 27 个文件在“外部参考、不打包、`-@16`”下对比：samtools 49.78%，pbgz CLI 49.59%，
  差 0.19 pp；主要差异来自 QUAL prior 发布时机。

### 10.2 版本

```text
samtools 1.23.1  BAM 双向、-T、fast、index、cat、reheader、pbgz-size  OK
samtools 1.24.1  同上                                              OK
samtools 1.25    同上                                              OK
```

构建脚本按 `version.sh` 自动选择 `patches/1.23.1`、`patches/1.24.1`、
`patches/1.25`；三个版本各自用对应源码生成补丁，不做跨版本模糊套用。

### 10.3 参考修复

修复 `hts_set_fai_filename()` 的悬挂 `else` 后：

```text
con_sorted.bam: 26,534,283 → 26,150,563 B（-T 生效，不打包）
SRR37234016:    204,670,381 → 153,114,609 B（30.15% → 22.56%）
```

### 10.4 线程

- 文件输入 `-@16` 能真正生效；stdin 保持单线程。
- 读线程重启只允许在 header 之后、第一条记录之前。

### 10.5 libdeflate

- pbgz CLI `decompress -b`：con_sorted 3.32 → 2.50 s；3 GB BAM 47.06 → 45.49 s。
- samtools `view -b`：con_sorted 3.7 → 3.6 s；3 GB BAM 52.56 → 50.71 s。
- 输出 BAM 大小变化 <1%，checksum 全部一致。

### 10.6 测试

```text
526 tests, 525 passed, 1 skipped
changed/new line coverage: 82.90% (1687 / 2035)
```

---

## 11. 代码清单

| 路径 | 作用 |
|---|---|
| `include/pbgz/pbgz.h` | C ABI：会话、IO、options、raw BAM 读写、索引 |
| `include/pbgz/pbgz_hts.h` | htslib 记录桥 API |
| `src/api/pbgz_session.cpp` | 会话、延迟启动、线程/参考/索引、队列 |
| `src/hts/pbgz_hts.cpp` | `sam_hdr_t`/`bam1_t` ⇄ 原生 BAM 记录（无 SAM 转换）；批缓冲 |
| `src/io/queue_io.*` | `ByteQueue`、QueueIOReader/Writer |
| `src/io/callback_io.*` | `pbgz_io` 回调 → IOReader/Writer |
| `src/pbgz_context.*` | 每引擎运行时上下文 |
| `src/compress_engine.*` / `decompress_engine.*` | 压缩/解压流水线 |
| `src/block_wrapper.*` | 块读写、BamWriter、render/deflate 池 |
| `src/codec_selector.*` / `src/qual_selector.*` | 试压、QUAL prior |
| `src/utils/path_util.*` | BGZF 解压后大小估算、gzip 校验 |
| `src/bgzf_parallel.h` | BGZF 并行解压/压缩 |
| `integration/htslib-pbgz/patches/<version>/htslib-pbgz.patch` | htslib 格式/索引/EOF/线程/参考接入 |
| `integration/htslib-pbgz/patches/<version>/samtools-pbgz.patch` | `pbgz-size`、cat、reheader、index、cram-size |
| `integration/htslib-pbgz/pbgz_glue.c/.h` | hFILE 桥、区域过滤、统计/索引桥 |
| `integration/htslib-pbgz/build-samtools-pbgz.sh` | 一键构建（含 libdeflate） |
| `docs/samtools_pbgz_usage.md` | 使用说明 |
| `docs/testing.md` | 测试与覆盖率 |

---

## 12. 结论

适配的核心是：**htslib 只增加一个格式分支，pbgz 只增加一层薄 C ABI；记录格式转换发生在
pbgz 的 worker 侧，容器、块、coder、参考、索引、统计全部复用同一套实现。**

这样既保证 samtools 与 pbgz CLI 的格式完全互通，又不会把 pbgz 的格式逻辑复制到
htslib/samtools 中；后续新增命令只要走 `sam_read1/sam_write1/sam_hdr_*`，就自动获得
pbgz 支持。
