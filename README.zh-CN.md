[English](README.md) | [中文](README.zh-CN.md)

# PBGZ

- 可以理解为： **P**hytium & **B**IG 的研究人员一起发起的一个极具竞争力的高速.高压缩比大型 **G**enomic数据或大型通用数据的压缩(**Z**ip)工具。
- 也可以理解为：支持PB级别的 **G**enomic数据或大型通用数据的压缩(**Z**ip)工具。

# PBGZ 的优势

- 极致压缩率：最高可达 gzip 的8倍。
- 极致加解压速度：最高可达 gzip 的13倍。
- 先进算法：采用 Phytium ResearchLab 在2021 全球压缩竞赛中 平衡组第2名的 FC 高效压缩算法
- 多平台支持：在Intel/AMD等x86_64 和 飞腾等ARMv8体系结构 CPU 上均可高效运行；支持 麒麟.Ubuntu等Linux 和 MAC OSX 操作系统。
- 多种数据支持：针对 FASTQ、SAM 和 BAM 基因数据专门优化，同时支持任意二进制文件的压缩；
- 完全自由开放：基于 MIT + NO CLAUDE License（MITNC-1.0）源码开放，除 Anthropic, PBC 及其关联方外，允许任何人或组织使用、修改和分发。

![alt text](images/gdcc2021.png)


| 指标/特性              | 平台    | GZip (.gz)    | Enancio (.ora)                               | Ours                             |
|----------------------|---------|---------------|-----------------------------------------------|---------------------------------|
| **压缩率**            | NovaSeq | 17.01%        | 2.7%                                          | 2.4%                            |
|                      | T7      | 35.51%        | ---                                           | 17.03%                          |
| **压缩速度**           | NovaSeq| 19.54MB/s     | 240MB/s (白皮书)                               | **265.84MB/s**                   |
|                       | T7      | 12.87MB/s     | ---                                           | **144MB/s**                     |
| **发布包不需要字典数据** |        | Yes           | No, 发布包必须配600MB的字典                      | Yes (直接使用用户的fasta)           |
| **支持多物种参考基因组** |        | ---           | No, 目前受发布包600MB字典数据影响，实际很难支持多种物种基因数据。 | Yes, 可以广泛支持所有物种  |
| **支持的体系结构**      |        | x86_64，ARMv8  | x86_64                                        | x86_64，ARMv8                    |
| **解压不需要参考基因组** |        | Yes           | No，必须依赖发布包的bin数据                       | Yes                              |
| **支持MD5校验**        |        | No            | Yes                                           | Yes                              |
| **支持多个压缩包直接合并**|       | Yes             | No                                           | Yes                             |

## 支持的数据与子命令

- **输入数据**：FASTQ（纯文本或 `.gz`）、SAM（纯文本或 `.gz`）、BAM（BGZF 或 `.bam.gz`）以及任意二进制文件。参考基因组为 FASTA 或 `.gz` 压缩的 FASTA 文件。参考索引支持 PBGZ 原生 `.ni` 文件，也支持 CRAM 风格的 `.fai`（BGZF 压缩参考还需 `.gzi`）索引。
- **子命令**：
  - `compress`：压缩文件为 PBGZ 归档
  - `decompress`：还原原始文件（支持解压为 gzip 或 BAM）
  - `index`：为 SAM/BAM PBGZ 归档创建 `.pbgzi` 比对索引
  - `stats`：按数据系列或按块显示压缩统计
  - `sort`：对 SAM/BAM 文件排序
  - `makeref`：从 FASTA 文件构建可复用的 `.ni` 参考索引

> **索引功能约束：** 压缩命令的 `-i (index)` 参数和解压命令的 `-p (position)` 参数仅适用于 SAM/BAM 文件/归档；`index` 命令仅适用于 SAM/BAM PBGZ 归档。对 FASTQ 或其他非 SAM/BAM 数据使用这些功能会返回非零失败码并输出错误提示，不会生成输出文件。

## 安装说明

### 系统要求

- **操作系统**: Linux (Ubuntu, 麒麟等), macOS
- **架构**: x86_64 (Intel/AMD), ARMv8 (飞腾等)
- **编译器**: GCC 7.0+ 或 Clang 8.0+
- **CMake**: 版本 3.10 或更高
- **内存**: 建议 4GB 以上内存用于编译

### 依赖库

PBGZ 使用以下第三方库，完整的版权声明、许可证条款和源码位置见 [NOTICE.md](NOTICE.md)。

从 `3rd_party/` 下的源码包构建：

- **Intel ISA-L**（2.32.1，BSD-3-Clause）：isa-l inflate 支持
- **libdeflate**（1.26，MIT）：高性能 DEFLATE 压缩/解压
- **HTSlib**（1.25，MIT/Expat；随附的 `cram/` 和 `htscodecs` 组件使用 BSD-3-Clause/Public Domain）：基因数据处理与 BGZF 支持
- **JsonCpp**（1.9.8，Public Domain / MIT）：JSON 解析和生成
- **Zstandard**（1.5.7，BSD-3-Clause 或 GPLv2 双许可；本项目使用 BSD-3-Clause 选项）：Zstandard 压缩支持
- **bzip2**（1.0.8，bzip2 BSD 风格许可）：bzip2 压缩支持
- **zlib**（1.3.2，zlib 许可）：zlib 压缩支持

源码树内置：

- **FarmHash** 和 **CityHash**（MIT）：哈希与校验和支持
- **libsais**（2.12.1，Apache-2.0 WITH LLVM Exceptions）：后缀数组与 BWT 构建
- **libbsc 衍生的 FC 编解码源码**（Apache-2.0）：FC 压缩引擎
- **PPMd**（Public Domain）：参考序列打包的 PPMd 编解码
- **cfgpath**（Public Domain）：配置路径辅助
- **GoogleTest**（1.17.0，BSD-3-Clause，仅测试使用）：单元测试框架

### 快速安装

#### 1. 克隆仓库

```bash
git clone https://github.com/PBGZip/pbgz.git
cd pbgz
```

#### 2. 构建第三方依赖库

```bash
# 首先构建所有第三方依赖库
cd 3rd_party
./build.all.gcc.sh
cd ..
```

#### 3. 编译主程序

```bash
# 编译 Release 版本（推荐用于生产环境）
./build-release.sh

# 或者编译 Debug 版本（用于开发调试）
./build-debug.sh

# 可选：带调试符号的 Release 版本
./build-release-profile.sh
```

#### 4. 验证安装

```bash
# 检查依赖库
./scripts/check_dependencies.sh

# 运行测试（Debug 构建后执行；请按实际架构调整目录名）
./build-x86_64-gcc-debug/test/pbgz_test
```

#### 可选：PGO 构建（ARM64 Linux + GCC）

```bash
# 准备训练集和参考索引
./pgo_prepare.sh --out /path/to/pgo \
    --pair reads.sam /path/to/ref.fa \
    --pair reads.bam /path/to/ref.fa

# 使用 profile-guided optimization 构建
./build-release.sh --pgo --pgo-data=/path/to/pgo
```

### 预编译版本

如果您不想从源码编译，可以使用预编译版本：

```bash
# 下载预编译版本
wget https://github.com/PBGZip/pbgz/releases/latest/download/pbgz-linux-x86_64.tar.gz

# 解压
tar -xzf pbgz-linux-x86_64.tar.gz

# 添加到 PATH
export PATH=$PWD/pbgz/bin:$PATH
```

## 使用指南

### samtools 支持与用法

打过补丁的 samtools/htslib（1.23.1、1.24.1 或 1.25）可以直接读写 `.pbgz`。读写两端都使用原生 BAM 记录与结构化 BAM 列，不经过 SAM 文本转换。

#### 构建带补丁的 samtools

准备对应版本的 samtools 源码（需要 `htslib/` 目录；若 htslib 单独发布，可设置 `HTSLIB_SRC`）：

```bash
cd /path/to/samtools-adapter
./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.24.1
```

脚本会从 `version.sh` 读取版本，自动选择 `integration/htslib-pbgz/patches/<version>/`，把源码复制到 `build-samtools-pbgz/`，应用 htslib/samtools 补丁，并构建 pbgz 的 `pbgz_core`/`pbgz_api`/`pbgz_hts` 以及 samtools 可执行文件：

```text
build-samtools-pbgz/samtools
```

常用环境变量：

```bash
WORK=/tmp/samtools-pbgz JOBS=16 \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.24.1

# 没有 ncurses 时
CONFIGURE_ARGS="--without-curses" \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.25
```

仓库自带的 libdeflate 同时用于 `pbgz decompress -b` 的 BGZF 输出和构建出的 htslib（`--with-libdeflate`）。BAM 内容不变，输出大小可能和 zlib 略有差异。

下面的示例假设：

```bash
SAMTOOLS=/path/to/samtools-adapter/build-samtools-pbgz/samtools
```

#### 快速开始

```bash
# BAM -> pbgz
$SAMTOOLS view -O pbgz -o out.pbgz in.bam

# 读取 pbgz
$SAMTOOLS view out.pbgz

# 检查完整性
$SAMTOOLS quickcheck out.pbgz

# 建索引并做区域查询
$SAMTOOLS index out.pbgz
$SAMTOOLS view out.pbgz chr1:1000-2000

# 统计
$SAMTOOLS flagstat out.pbgz
$SAMTOOLS idxstats out.pbgz
```

#### 写 pbgz

```bash
# 默认 archive 模式：压缩率最高；BAM 使用结构化 BAM 列
$SAMTOOLS view -O pbgz -o out.pbgz in.bam

# fast 模式：更快档位；BAM 同样使用结构化 BAM 列
$SAMTOOLS view -O pbgz,mode=fast -o fast.pbgz in.bam

# 压缩级别（1-9）；注意 samtools view -l 是 library 过滤
$SAMTOOLS view -O pbgz,level=9 -o best.pbgz in.bam

# 排序 / 合并
$SAMTOOLS sort -O pbgz -o sorted.pbgz in.bam
$SAMTOOLS index sorted.pbgz
$SAMTOOLS merge -O pbgz -o merged.pbgz a.bam b.bam
$SAMTOOLS merge -O pbgz -o merged.pbgz a.pbgz b.pbgz

# 线程、参考基因组、压缩时建索引
$SAMTOOLS view -@ 8 -O pbgz -o out.pbgz in.bam
$SAMTOOLS view -@ 8 -T ref.fa -O pbgz -o out.pbgz in.bam
$SAMTOOLS view -T ref.fa out.pbgz
$SAMTOOLS makeref ref.fa -o ref.fa.ni -@ 8   # 构建可复用参考索引
$SAMTOOLS view --write-index -O pbgz -o out.pbgz in.bam
```

当 pbgz 归档使用了参考编码且未打包参考序列时，读取必须提供 `-T ref.fa`；若参考同目录存在可读的 `<ref>.ni` 会自动复用。`-@ N` 对读写都生效；对可 seek 输入，pbgz reader 会在读完 header 后以 N 个 worker 重启。开始消费记录后再修改线程数会返回 `PBGZ_ERR_STATE`；不可 seek 的 stdin 保持单线程。

#### 读 pbgz、索引与区域查询

```bash
$SAMTOOLS view out.pbgz                  # SAM 文本
$SAMTOOLS view -b -o out.bam out.pbgz    # BAM
$SAMTOOLS view -H out.pbgz               # 仅 header
$SAMTOOLS view -c out.pbgz               # 计数
$SAMTOOLS view -q 30 -f 2 out.pbgz       # 条件过滤
$SAMTOOLS view -L regions.bed out.pbgz   # BED 过滤
$SAMTOOLS view -M out.pbgz chr1:1-1000 chr1:5000-6000
$SAMTOOLS view --region-file regions.txt out.pbgz

$SAMTOOLS index out.pbgz
# 生成 out.pbgz.pbgzi 和 out.pbgz.pbgzi.stats
$SAMTOOLS idxstats out.pbgz
```

区域查询通过 `.pbgzi` 定位候选块，解码后在块内过滤记录。`-M` 多区间会先 seek 到最小区间，再对后续区间过滤/去重。`idxstats` 直接读取 `.pbgzi.stats` sidecar；旧索引没有该文件时会回退到扫描。

#### 压缩统计

`pbgz stats` 只读取容器元数据（不解码记录），按数据系列/字段汇总压缩前/后大小、压缩率和编码器；打过补丁的 samtools 用 `pbgz-size` 提供相同输出：

```bash
pbgz stats file.pbgz
pbgz stats file.pbgz -v          # 按编码器展开
pbgz stats file.pbgz -B          # 按块显示
pbgz stats file.pbgz -o stats.txt

$SAMTOOLS pbgz-size out.pbgz
$SAMTOOLS pbgz-size -v out.pbgz
$SAMTOOLS pbgz-size -B out.pbgz
$SAMTOOLS pbgz-size -o stats.txt out.pbgz
```

默认列为 `Content_ID`、`Uncomp.size`、`Comp.size`、`Ratio`、`Method`、`Data_series`、`SAM_FIELD`，末尾输出 package/block/record/file-size 汇总。统计需要可 seek 的 pbgz 文件，不支持 stdin。`samtools cram-size` 仍然只处理 CRAM，遇到 pbgz 会提示使用 `samtools pbgz-size`。

#### 其他命令、管道与互通

```bash
$SAMTOOLS flagstat out.pbgz
$SAMTOOLS stats out.pbgz
$SAMTOOLS depth out.pbgz
$SAMTOOLS coverage out.pbgz
$SAMTOOLS mpileup out.pbgz
$SAMTOOLS fastq -0 reads.fq out.pbgz
$SAMTOOLS fasta -0 reads.fa out.pbgz
$SAMTOOLS bedcov regions.bed out.pbgz

# reheader：记录级重编码；新 header 必须保留旧 header 的全部参考名
$SAMTOOLS reheader new.header.sam in.pbgz > out.pbgz
$SAMTOOLS reheader -T ref.fa new.header.sam in.pbgz > out.pbgz

# cat：原生字节级拼接；各输入 header 必须一致（忽略 @PG/@CO）
$SAMTOOLS cat -o combined.pbgz a.pbgz b.pbgz

# stdin 输入和 stdout/管道输出直接流式传输
$SAMTOOLS view -c - < in.pbgz
$SAMTOOLS view -O pbgz -o - in.bam > out.pbgz

# 与 pbgz CLI 互通
pbgz decompress out.pbgz -o roundtrip.sam
pbgz decompress out.pbgz -b -o roundtrip.bam
pbgz compress in.bam -o cli.pbgz
$SAMTOOLS view cli.pbgz
```

注意事项：

- 支持 `cat in.pbgz | samtools view -` 等 stdin 流式输入，也支持 stdout/管道流式输出；只有输出到普通文件且内嵌尾部参考的归档解压时需要可 seek 的文件输入，从管道读取会报错。
- 支持 stdin 输入和 stdout/管道输出直接流式传输，不使用临时文件。输出到普通文件且内嵌参考基因的归档把参考放在尾部，因此解压时需要可 seek 的文件输入。
- pbgz 不支持 `samtools reheader -i`；`samtools cat` 只接受 header 一致的文件，否则请使用 `samtools merge`。
- `samtools index` 要求输入坐标有序。新格式以固定 32 字节 End Frame 结尾，`samtools quickcheck` 据此检查包的完整性；旧的动态 meta 格式不再由 quickcheck 支持。
- 区域查询是块级 seek，块内仍需解码过滤。
- 打补丁后的 samtools 构建硬依赖 libpbgz，没有 `--disable-pbgz` 开关。
- 外部参考归档的 header/元数据与仅需 flag/坐标的命令不再要求 `-T`：`quickcheck`、`view -H`、`idxstats`（含索引 sidecar）和 `flagstat` 均可在不提供 FASTA 时工作；需要完整记录内容的命令（`view`、`mpileup`、`fastq` 等）仍需 `-T ref.fa`，因为必须解码 SEQ。
- `samtools makeref [options] ref.fa` 可从 FASTA 构建可复用 PBGZ `.ni` 参考索引（默认输出 `ref.fa.ni`，支持 `-o`、`-@`/`-t`、`-f`），等价于 `pbgz makeref`。

### 基本用法

PBGZ 采用子命令设计，支持五种主要操作：压缩、解压、创建索引、SAM/BAM 排序和创建参考索引。

```bash
# 查看帮助
pbgz help                    # 显示通用帮助
pbgz help compress           # 显示压缩命令帮助
pbgz help decompress         # 显示解压命令帮助
pbgz help index              # 显示索引命令帮助
pbgz help stats              # 显示统计命令帮助
pbgz help sort               # 显示排序命令帮助
pbgz help makeref            # 显示 makeref 命令帮助

# 查看版本
pbgz version
```

#### 压缩文件

```bash
# 基本压缩
pbgz compress input.fastq -o output.pbgz

# 使用参考基因组（推荐，可获得更好的压缩比）
pbgz compress input.fastq -o output.pbgz -r reference.fa

# 基于参考基因组的 SAM/BAM 压缩，并生成 .pbgzi 索引
pbgz compress input.sam -o input.sam.pbgz -r reference.fa -i
pbgz compress input.bam -o input.bam.pbgz -r reference.fa -m fast

# 复用由 `pbgz makeref` 生成的参考索引（仍必须提供 -r）
pbgz compress input.sam -o input.sam.pbgz -r reference.fa --ni reference.fa.ni

# 指定输出目录
pbgz compress input.fastq -O /output/directory/

# 指定线程数和压缩级别
pbgz compress input.fastq -o output.pbgz -t 8 -l 6
```

压缩模式：`-m archive`（默认）追求最高压缩率；`-m fast` 使用更快的编码档位，速度更快但体积略大。BAM 输入在两种模式下都使用结构化 BAM 列编码（不转换为 SAM）。

#### 解压文件

```bash
# 基本解压
pbgz decompress input.pbgz

# 指定输出文件名
pbgz decompress input.pbgz -o output.fastq

# 解压为gzip格式
pbgz decompress input.pbgz -z

# 将 SAM 归档解压为 BAM
pbgz decompress input.sam.pbgz -b -o output.bam

# 提取 SAM/BAM 区域（需要归档同目录下的 .pbgzi 索引）
pbgz decompress input.sam.pbgz -p chr1:1000-2000 -o region.sam

# 使用参考基因组（如果需要）
pbgz decompress input.pbgz -r reference.fa --ni reference.fa.ni
```

`-p` 区域提取仅适用于 SAM/BAM 归档，并且需要 `.pbgzi` 索引（由 `compress -i` 或 `pbgz index` 生成）。对非 SAM/BAM 归档使用 `-p` 会返回非零失败码并提示：

```text
The -p (position) parameter is only valid for SAM/BAM files.
```

#### 创建 SAM/BAM 索引

```bash
# 生成 input.sam.pbgz.pbgzi
pbgz index input.sam.pbgz

# 指定输出目录或文件名
pbgz index input.bam.pbgz -O /output
pbgz index input.bam.pbgz -o /path/custom.pbgzi
```

`pbgz index` 与 `compress -i` 生成的 `.pbgzi` 索引格式一致。对 FASTQ 或其他非 SAM/BAM 归档执行 `index` 会失败并提示：

```text
The index command is only valid for SAM/BAM pbgz files.
```

对 FASTQ 使用 `compress -i`（或对非 SAM/BAM 输入使用 `-i`）会失败并提示：

```text
The -i (index) parameter is only valid for SAM/BAM files.
```

#### 参考索引（`makeref`）

`pbgz makeref` 从 FASTA/FASTA.gz 文件构建可复用的 `.ni` 参考索引。PBGZ 也支持读取 CRAM 风格的参考索引：`.fai`，以及参考为 BGZF 压缩时的 `.gzi`（同时兼容 `.gti` 拼写）。PBGZ 不会隐式创建参考索引，`-N` 也不会替代 `-r`；`-r` 始终决定实际使用的参考序列。

索引查找规则：

- **未指定 `-N`/`-X`**：优先查找参考同目录的 `<reference>.ni`；不存在时查找 `<reference>.fai`。如果参考是 BGZF 压缩文件，还必须同时存在对应的 `<reference>.gzi`（或 `.gti`）。
- **`-N <path>`**：如果路径是有效 NI 文件则使用 NI；否则按 FAI 解析并使用该 FAI。对于 BGZF 参考，会在 FAI 文件同目录查找 GZI 索引；找不到则报错。
- **`-X <dir>`**：在指定目录中查找索引，优先 `<dir>/<reference>.ni`，找不到再找 `<dir>/<reference>.fai`。对于 BGZF 参考，该目录必须同时存在 FAI 和 GZI，只有其中一个时报错。
- **按需读取**：SAM/BAM 解压以及使用 `-n` 压缩时，会预留完整 squash 大小的缓冲区，并在首次访问时按 4 MB 块从 FASTA/BGZF 或 NI 加载参考区间，块不会淘汰，因此随机访问时每块最多读取一次；不会一上来就把整个 FASTA 加载完。相同模式下 NI 与 FAI 生成的归档字节完全一致。

```bash
# 构建并使用 PBGZ 原生 NI 索引
pbgz makeref reference.fa -o reference.fa.ni
pbgz compress input.sam -o input.sam.pbgz -r reference.fa -N reference.fa.ni
pbgz decompress input.sam.pbgz -r reference.fa -N reference.fa.ni -o output.sam

# 使用 CRAM 风格 FAI/GZI 索引（samtools faidx 会生成 .fai；BGZF 参考同时生成 .gzi）
samtools faidx reference.fa
pbgz compress input.bam -o input.bam.pbgz -r reference.fa -N reference.fa.fai -n -t 16

# 索引文件放在单独的目录
pbgz decompress input.bam.pbgz -r reference.fa -X /path/to/indexes -b -o output.bam -t 16
```

对于 BGZF 压缩参考（例如 `reference.fa.gz`），执行 `samtools faidx reference.fa.gz` 会生成 `reference.fa.gz.fai` 和 `reference.fa.gz.gzi`。

`-r` 始终决定实际使用的参考序列。`.ni` 文件与参考文件名不匹配或校验失败时会给出警告并回退到读取 FASTA；显式选择的 FAI/GZI 会进行有效性检查，缺少必需的 GZI 索引时报错。`makeref` 采用两遍流式实现，大参考基因组无需完整加载到内存。

#### SAM/BAM 排序

```bash
# 对 SAM 文件排序
pbgz sort input.sam -o sorted.sam

# 输出到指定目录（生成 input.sort.sam）
pbgz sort input.sam -O /output

# 对 BAM 文件排序（BAM 输入默认输出 BAM）
pbgz sort input.bam -o sorted.bam
pbgz sort input.bam -O /output        # 生成 input.sort.bam

# 对 SAM 文件排序并输出 BAM
pbgz sort input.sam -b -o sorted.bam
```

#### 查看压缩统计 (stats)

```bash
pbgz stats input.pbgz       # 按数据系列汇总压缩前/后大小、压缩率、编码器
pbgz stats input.pbgz -v    # 按编码器展开
pbgz stats input.pbgz -B    # 查看每个块
```

支持 pbgz 的 samtools 也提供相同统计：

```bash
samtools pbgz-size input.pbgz
samtools pbgz-size -v input.pbgz
```

列定义和输出格式见上文「samtools 支持与用法」中的压缩统计说明；`pbgz stats` 与 `samtools pbgz-size` 输出一致。

### 命令行参数说明

#### 压缩参数 (compress)
- `-o, --outfile`: 指定输出文件名（`-` 表示输出到管道）
- `-O, --outdir`: 指定输出目录
- `-r, --reference`: 指定参考基因组文件（FASTA/FASTA.gz，基因数据压缩推荐）
- `-N, --ni`: 使用预构建的 NI 或 FAI 参考索引；仍需提供 `-r`；省略时优先使用参考同目录的 `<reference>.ni`，不存在则使用 `<reference>.fai`（BGZF 参考还需 GZI）
- `-X, --index-dir`: 指定索引查找目录（未指定 `-N` 时生效）：优先 `<dir>/<reference>.ni`，找不到再找 `<dir>/<reference>.fai`（BGZF 参考还需 GZI）
- `-n, --refunpack`: 不将压缩后的参考序列打包进归档；解压时需要提供参考基因组
- `-t, --threads`: 指定线程数（1-1024，默认为CPU核心数）
- `-l, --level`: 压缩级别（1-9，1最快，9压缩比最好，默认5）
- `-m, --mode`: 压缩模式：`archive`（默认，最高压缩率）或 `fast`（更快档位；BAM 在两种模式下均使用结构化列）
- `-e, --remove`: 压缩成功后删除原文件
- `-f, --force`: 强制覆盖输出文件
- `-i, --index`: 压缩时创建 `.pbgzi` 索引（仅 SAM/BAM）
- `-s, --stat`: 显示统计信息
- `-v, --verbose`: 显示各字段的编解码器选择和压缩速度
- `-g, --loglevel`: 日志级别 1-6（debug=1 ... off=6）
- `-G, --logfile`: 指定日志文件

#### 解压参数 (decompress)
- `-o, --outfile`: 指定输出文件名（`-` 表示输出到管道）
- `-O, --outdir`: 指定输出目录
- `-r, --reference`: 指定参考基因组文件（某些压缩文件需要）
- `-N, --ni`: 使用预构建的 NI 或 FAI 参考索引；仍需提供 `-r`；省略时优先使用参考同目录的 `<reference>.ni`，不存在则使用 `<reference>.fai`（BGZF 参考还需 GZI）
- `-X, --index-dir`: 指定索引查找目录（未指定 `-N` 时生效）：优先 `<dir>/<reference>.ni`，找不到再找 `<dir>/<reference>.fai`（BGZF 参考还需 GZI）
- `-p, --position`: 指定基因区域（`chr1:1000-2000`、`chr1:1000`、`chr1:1000-` 或 `chr1`）；返回参考跨度与该区间重叠的记录，需 `.pbgzi` 索引（仅 SAM/BAM 归档）
- `-z, --gz`: 解压为 gzip 格式
- `-b, --bam`: 将 SAM 归档解压为 BAM 格式
- `-e, --remove`: 解压成功后删除原归档文件
- `-t, --threads`: 指定线程数
- `-f, --force`: 强制覆盖输出文件
- `-v, --verbose`: 显示编解码器选择和统计信息
- `-g, --loglevel`, `-G, --logfile`: 日志相关参数

#### 索引参数 (index)
- `-o, --outfile`: 指定索引输出文件名
- `-O, --outdir`: 指定输出目录
- `-f, --force`: 强制覆盖输出文件
- `-t, --threads`: 指定线程数
- `-v, --verbose`, `-g, --loglevel`, `-G, --logfile`: 输出与日志选项

#### 排序参数 (sort)
- `-o, --outfile`: 指定输出文件名
- `-O, --outdir`: 指定输出目录
- `-z, --gz`: 输出 gzip 压缩的文本文件
- `-b, --bam`: 输出 BAM 格式（BAM 输入默认输出 BAM）
- `-f, --force`: 强制覆盖输出文件
- `-t, --threads`: 指定线程数
- `-v, --verbose`, `-g, --loglevel`, `-G, --logfile`: 输出与日志选项

#### 参考索引参数 (makeref)
- `-o, --outfile`: 指定输出 `.ni` 文件名
- `-O, --outdir`: 指定输出目录
- `-f, --force`: 强制覆盖输出文件
- `-t, --threads`: 指定线程数
- `-g, --loglevel`, `-G, --logfile`: 日志选项

### 环境变量

- `PBGZ_PROF`：设为 `1`（或 `on`）开启内置流水线剖析器。它统计「读取 → 并行压缩 → 写出」各阶段耗时
  （reader / worker / writer 三个线程，以及 SAM/BAM 执行器内部逐列的开销），每块只读几次时钟；程序结束时
  把各分类的总耗时、调用次数与占墙钟比例打印到 **stderr**。未设置该变量时完全不读时钟，对正常运行无影响。
  分类定义见 `src/profile_stats.h`。

```bash
PBGZ_PROF=1 pbgz compress sample.bam -r hg38.fa -o sample.pbgz -t 16 -l 9
```

- `PBGZ_PGO` / `PBGZ_PGO_DATA`：等价于 `build-release.sh --pgo` / `--pgo-data=DIR`，用于 PGO 构建。

### 使用示例

#### 示例1：压缩 FASTQ 文件


```bash
# 压缩基因测序数据
pbgz compress sample_NovaSeq.fastq -o sample_NovaSeq.pbgz -r hg38.fa -l 9 -t 16
```

#### 示例2：解压缩

```bash
# 解压并验证
pbgz decompress sample_NovaSeq.pbgz -o sample_NovaSeq.fastq -t 16
```

#### 示例3：SAM/BAM 压缩、建索引与区域提取

```bash
# 基于参考序列压缩 SAM，并生成 sample.sam.pbgz.pbgzi
pbgz compress sample.sam -o sample.sam.pbgz -r hg38.fa -i -t 16

# 单独创建或重建索引（生成的 .pbgzi 格式一致）
pbgz index sample.sam.pbgz

# 提取区域（加 -b 输出 BAM，否则输出 SAM）
pbgz decompress sample.sam.pbgz -p chr20:1000000-2000000 -o region.sam -t 16
```

#### 示例4：参考索引

```bash
# PBGZ 原生 NI 索引
pbgz makeref hg38.fa -o hg38.fa.ni -t 16
pbgz compress sample.bam -o sample.bam.pbgz -r hg38.fa --ni hg38.fa.ni -t 16

# CRAM 风格 FAI 索引（BGZF 参考为 FAI+GZI）
samtools faidx hg38.fa
pbgz compress sample.bam -o sample.bam.pbgz -r hg38.fa -N hg38.fa.fai -n -t 16
pbgz decompress sample.bam.pbgz -r hg38.fa -X /path/to/indexes -b -o sample.out.bam -t 16
```

### 性能优化建议

#### 压缩优化

1. **使用参考基因组**: 对于基因数据，使用参考基因组可以显著提高压缩率
2. **选择合适的压缩级别**:
   - 级别 1-3: 速度快，压缩率一般
   - 级别 4-6: 平衡速度和压缩率（推荐）
   - 级别 7-9: 压缩率最高，速度较慢
3. **多线程**: 根据CPU核心数设置合适的线程数
4. **复用参考索引**: 使用 `pbgz makeref` 生成一次 `.ni` 文件并通过 `--ni` 复用，或通过 `-N`/`-X` 复用 FAI/GZI 索引（可由 `samtools faidx` 生成）
5. **选择压缩模式**: 默认 `-m archive` 压缩率最高，`-m fast` 适合更快的 BAM 压缩

#### 解压优化

1. **多线程解压**: 使用多线程可以显著提高解压速度
2. **验证选项**: 在生产环境中建议开启 MD5 验证
3. **内存使用**: 解压过程会使用一定内存，建议系统内存充足

### 故障排除

#### 常见问题

1. **依赖库缺失**
   ```bash
   # 检查依赖
   ./scripts/check_dependencies.sh

   # 重新构建依赖
   cd 3rd_party && ./build.all.gcc.sh
   ```

2. **运行时错误**
   ```bash
   # 检查库文件路径
   export LD_LIBRARY_PATH=/path/to/pbgz/3rd_party/release/lib:$LD_LIBRARY_PATH

   # 使用日志模式查看错误信息
   pbgz compress input.txt -o output.pbgz -g 2
   ```


#### 调试模式

启用详细输出进行问题诊断：

```bash
pbgz compress input.fastq -o output.pbgz -g 1
```

### 高级功能

#### 流式压缩

PBGZ 支持流式压缩，适合处理大文件或管道操作：

```bash
# 从管道压缩
cat large_file.fastq | pbgz compress -o compressed.pbgz

# 解压到管道
pbgz decompress compressed.pbgz -o - | grep "sequence"
```

## 贡献指南

欢迎社区贡献。请查看 [CONTRIBUTING.md](CONTRIBUTING.md) 了解详细信息。

## 许可证

本项目基于 MIT + NO CLAUDE License（MITNC-1.0，SPDX：`LicenseRef-MITNC-1.0`）源码开放。完整条款（含第 2 节 NO CLAUDE EXCLUSION）详见 [LICENSE](LICENSE) 文件。许可模板来自 [the-shop/mitnc](https://github.com/the-shop/mitnc)。
第三方组件的版权声明和许可证信息详见 [NOTICE.md](NOTICE.md)。

## 致谢

- Intel ISA-L 库用于压缩算法优化
- HTSlib 库用于基因数据处理
- libsais、libbsc/FC 编解码源码、FarmHash、CityHash、libdeflate、Zstandard、bzip2、zlib、JsonCpp、PPMd 及其他第三方组件，详见 [NOTICE.md](NOTICE.md)
- FC 算法在 2021 全球压缩竞赛中获得平衡组第2名

## 联系我们

- 项目主页: https://github.com/PBGZip/pbgz
- 问题报告: https://github.com/PBGZip/pbgz/issues
- 邮箱: wenjinyang2729@phytium.com.cn
