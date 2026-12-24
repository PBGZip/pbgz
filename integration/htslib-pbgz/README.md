# htslib / samtools 的 PBGZ 集成补丁（1.23.1 / 1.24.1 / 1.25）

该目录把 `samtools-adapter` 的 `pbgz_hts` 接到 htslib 的格式分发层，使
`samtools view/sort/flagstat/quickcheck/index` 直接支持 `.pbgz`。

完整使用说明见 [`docs/samtools_pbgz_usage.md`](../../docs/samtools_pbgz_usage.md)。

## 支持版本与补丁布局

`build-samtools-pbgz.sh` 会读取 samtools 源码里的 `version.sh`，自动选择
`patches/<version>/`：

```text
patches/1.23.1/htslib-pbgz.patch
patches/1.23.1/samtools-pbgz.patch
patches/1.24.1/htslib-pbgz.patch
patches/1.24.1/samtools-pbgz.patch
patches/1.25/htslib-pbgz.patch
patches/1.25/samtools-pbgz.patch
```

支持：

```text
samtools 1.23.1
samtools 1.24.1
samtools 1.25
```

| 文件 | 说明 |
|---|---|
| `patches/<version>/htslib-pbgz.patch` | htslib 补丁（hts.h/sam.h/hts.c/sam.c/Makefile/hts_internal.h） |
| `patches/<version>/samtools-pbgz.patch` | `sam_utils.c` 后缀/索引名、`bam_cat.c` 原生拼接、`bam_reheader.c` 记录级重写、`bam_index.c` 索引 `idxstats`、`pbgz_size.c` 新增 `samtools pbgz-size`、`cram_size.c` 对 pbgz 给出跳转提示 |
| `pbgz_glue.c` | htslib 内的 C 胶水层：`hFILE` callbacks + `sam_hdr_t/bam1_t` 转换（所有版本共用） |
| `pbgz_glue.h` | 胶水层声明 |

补丁路径以 samtools 源码根目录为基准（`patch -p1`）。不同版本的补丁内容
按对应源码重新生成，不要求跨版本通用。

## 应用

假设：

```bash
SAMTOOLS=/path/to/samtools-1.24.1
PBGZ=/home/huangmei/workspace/vscode/samtools-adapter
VERSION=1.24.1
```

```bash
cd "$SAMTOOLS"
patch -p1 < "$PBGZ/integration/htslib-pbgz/patches/$VERSION/htslib-pbgz.patch"
patch -p1 < "$PBGZ/integration/htslib-pbgz/patches/$VERSION/samtools-pbgz.patch"
cp "$PBGZ/integration/htslib-pbgz/pbgz_glue.c" htslib/
cp "$PBGZ/integration/htslib-pbgz/pbgz_glue.h" htslib/
```

## 一键构建（推荐）

准备 samtools 源码，并确保其中有 `htslib/`（或提供匹配的 `HTSLIB_SRC`）。
无需提前 `configure`，也不会修改原源码目录：

```bash
cd /path/to/samtools-adapter
./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.24.1
```

脚本会：

1. 读取 `version.sh`，选择 `patches/<version>`；
2. 用 CMake 构建 `pbgz` / `pbgz_api` / `pbgz_hts` 静态库；
3. 把 samtools 源码复制到 `build-samtools-pbgz/`（可用 `WORK=...` 覆盖）；
4. 在新副本里执行 `./configure --with-htslib=htslib`；
5. 应用对应版本的两个补丁并复制 `pbgz_glue.c/h`；
6. 用 `--with-libdeflate` 重新配置内置 htslib；
7. 构建 htslib 和 samtools，并链接 pbgz 静态库。

输出：

```text
build-samtools-pbgz/samtools
```

可用环境变量：

```bash
WORK=/tmp/samtools-pbgz JOBS=16 CONFIGURE_ARGS="--without-curses" \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.25

# samtools 与 htslib 分开发布时：
HTSLIB_SRC=/path/to/htslib-1.25 \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.25
```

如果源码树中没有 `htslib/`，脚本还会尝试使用 samtools 同级目录下的
`htslib-<version>/`。

依赖：CMake、make、gcc/g++、patch；`rsync` 可选（缺失时自动用 `cp -a`
回退）；zlib、bzip2、lzma、curl、OpenSSL 开发库；ncurses 可选。

## 手动构建

先构建 pbgz 的库：

```bash
cd "$PBGZ"
cmake -S . -B build-lib-check -DCMAKE_BUILD_TYPE=Release
cmake --build build-lib-check --target pbgz pbgz_api pbgz_hts -j8
```

再构建 htslib 和 samtools。pbgz 静态库是 C++，且 `pbgz_core` 与 htslib
互相引用 BGZF 符号，因此链接时需要 `--start-group`：

```bash
cd "$SAMTOOLS"

make -C htslib lib-static -j8 \
  CPPFLAGS="-I$PBGZ/include -I$PBGZ/3rd_party/release/bzip2/include \
            -I$PBGZ/3rd_party/release/libdeflate/include"

make samtools -j8 \
  CPPFLAGS="-I$PBGZ/include -I$PBGZ/3rd_party/release/bzip2/include \
            -I$PBGZ/3rd_party/release/libdeflate/include" \
  HTSLIB_LIB="-Wl,--start-group htslib/libhts.a \
    $PBGZ/build-lib-check/src/libpbgz_hts.a \
    $PBGZ/build-lib-check/src/libpbgz_api.a \
    $PBGZ/build-lib-check/src/libpbgz_core.a \
    $PBGZ/build-lib-check/src/coder/libpbgz_coder.a \
    $PBGZ/build-lib-check/src/coder/ppmd/libpbgz_coder_ppmd.a \
    $PBGZ/build-lib-check/src/coder/fc/libpbgz_coder_fc.a \
    $PBGZ/build-lib-check/src/coder/libsais/libpbgz_libsais.a \
    -Wl,--end-group" \
  ALL_LIBS="$PBGZ/3rd_party/release/jsoncpp/lib/libjsoncpp.a \
    $PBGZ/3rd_party/release/zstd/lib/libzstd.a \
    $PBGZ/3rd_party/release/intel/isa-l/lib/libisal.a \
    $PBGZ/3rd_party/release/libdeflate/lib/libdeflate.a \
    $PBGZ/3rd_party/release/bzip2/lib/libbz2.a \
    $PBGZ/3rd_party/release/zlib/lib/libz.a \
    -lcurl -lcrypto -llzma -ldeflate -lstdc++"
```

## 已验证

```bash
# 读 pbgz
samtools view out.pbgz
samtools flagstat out.pbgz
samtools quickcheck out.pbgz
samtools view -b out.pbgz -o out.bam

# 写 pbgz
samtools view -O pbgz -o out.pbgz in.bam
samtools view -O pbgz,mode=fast -o fast.pbgz in.bam       # structured BAM columns
samtools sort -O pbgz -o sorted.pbgz in.bam
samtools view -@ 8 -1 -O pbgz -T ref.fa -o out.pbgz in.bam  # threads/level/reference

# 索引 + 区域
samtools index out.pbgz            # 生成 out.pbgz.pbgzi + .pbgzi.stats
samtools idxstats out.pbgz         # 直接读 .pbgzi.stats
samtools pbgz-size out.pbgz       # 数据系列压缩统计（pbgz stats 等价）
samtools pbgz-size -B out.pbgz    # 逐块视图
samtools cat -o cat.pbgz a.pbgz b.pbgz  # 要求 header 一致
samtools reheader new.hdr.sam in.pbgz > out.pbgz  # 记录级重编码
samtools reheader -T ref.fa new.hdr.sam in.pbgz > out.pbgz
samtools view -O pbgz -o - in.bam > out.pbgz   # stdout/管道输出（先落临时文件）
samtools view --write-index -O pbgz -o out.pbgz in.bam  # 压缩时直接生成索引
samtools view out.pbgz chr1:1000-2000

# 与 pbgz CLI 互通
pbgz decompress out.pbgz -b -o roundtrip.bam
samtools view $(pbgz compress x.bam -o cli.pbgz -r ref.fa)
```

## 当前限制

- 读写同时支持 archive 和 `-O pbgz,mode=fast`；两种模式的 BAM 都使用结构化列，读写均不转换为 SAM 文本。
- `samtools cat` 对多个 pbgz 输入做原生 byte 拼接；要求各输入 header 一致（忽略 `@PG`/`@CO`，`@SQ` 顺序也需一致），否则报错并建议用 `samtools merge`。输出 header 取第一个文件，且不会新增 `@PG` 行。
- `samtools reheader` 对 pbgz 采用**记录级重编码**：输出 archive 模式，`-i` 不支持；新 header 必须包含旧 header 的所有参考名（允许新增参考），必要时用 `-T ref.fa` 提供外部参考。
- 新写出的 pbgz 末尾总会有一个动态 meta 锚点（`pbgz_end`），`samtools quickcheck` 可据此检测截断；旧 pbgz 没有该锚点时返回“无法检查”，但读写不受影响。
- 输出到 stdout/管道时，pbgz writer 会先在 `TMPDIR`（默认 `/tmp`）写临时文件，close 时再复制到目标流，因此动态 meta 偏移仍可回填，`quickcheck` 标记也保留；需要预留与输出等量的临时空间。
- `-@` 线程数、`-T` 参考路径已通过延迟启动接到 pbgz options；压缩级别用
  `-O pbgz,level=N`（`samtools view -l` 是 library 过滤，不是压缩级别）。
- `hts_set_thread_pool()` 的共享 pool 会映射到 pbgz 内部线程数（在 writer/reader 还没启动时生效）。
- `samtools view --write-index` 已支持，会在 close 时生成 `.pbgzi`。
- 单区域查询通过 `.pbgzi` 做 **块级 seek**；记录仍在块内过滤。
- `sam_itr_regions()` / `-M` 多区间 iterator 已支持：先 seek 到最小 `(tid,beg)` 区间，再对后续区间做过滤/去重。
- `samtools index` / `--write-index` 会在 `.pbgzi` 旁写 `.pbgzi.stats`（每参考序列 mapped/unmapped 与 `*` 计数），`samtools idxstats` 直接读它，不再扫描记录。旧索引没有 sidecar 时会自动回退到扫描。
- `-T` 已转发到 pbgz 参考加载（外部参考、不打包）；打包/校验仍沿用 pbgz 核心。
- pbgz 输入需要可 seek；`samtools view - < file.pbgz` 可用，`cat file.pbgz | samtools view -` 这类非 seekable 管道目前不支持。
