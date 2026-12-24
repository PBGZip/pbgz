# 测试与覆盖率

## 运行单元测试

```bash
cmake -S . -B build-lib-check -DCMAKE_BUILD_TYPE=Release
cmake --build build-lib-check --target pbgz_test -j8
./build-lib-check/test/pbgz_test
```

当前基线：

```text
526 tests from 73 test suites
525 passed
1 skipped (CodecSelectorTest.RealQualityPrefersBwtCm)
```

## 覆盖率

```bash
./scripts/run_coverage.sh
```

脚本会：

1. 用 `-DPBGZ_ENABLE_COVERAGE=ON` 配置 `build-cov`；
2. 构建并运行 `pbgz_test`；
3. 用 `lcov` 采集 `src/` 覆盖率（排除 `3rd_party/`、googletest 和测试源码）；
4. 统计 **相对 `BASE_REF` 的新增/修改行覆盖率**，默认 `BASE_REF=HEAD`（即当前未提交改动）；
5. 低于 80% 时返回非零。

指定基线：

```bash
./scripts/run_coverage.sh HEAD~1
```

可用变量：

```bash
BUILD_DIR=/tmp/pbgz-cov JOBS=16 COVERAGE_MIN=80 ./scripts/run_coverage.sh
```

## 当前结果

```text
whole src/ lines : 63.0% (20841 / 33093)
whole src/ funcs : 75.9% (1990 / 2621)
changed/new lines: 82.90% (1687 / 2035)  >= 80% target
```

说明：

- 80% 的目标按“本次改动/新增的代码行”统计。`src/` 全量覆盖率包含 vendored 的
  `libsais`、`ppmd`、`farmhash`、`city` 以及历史 FASTQ/codec 分支，因此全量数字
  会明显低于新增适配层。
- 适配层和本轮新增代码的主要文件覆盖率：

```text
api/pbgz_api.cpp          100.0%
api/pbgz_session.cpp       84.7%
hts/pbgz_hts.cpp           90.2%
io/callback_io.cpp         91.9%
io/queue_io.cpp            96.1%
io_wrapper.cpp             80.9%
pbgz_index.cpp            100.0%
pbgz_context.cpp           88.2%
```

## 新增测试

```text
test/testcase/pbgz_adapter_io_testcase.cpp   回调 IO、ByteQueue、StagedPipeWriter
test/testcase/pbgz_index_testcase.cpp        SamIndex 查找/落盘/统计 sidecar
test/testcase/pbgz_manager_testcase.cpp      PbgzManager 计数器/进度开关/辅助函数
test/testcase/pbgz_engine_testcase.cpp       stdout 压缩的 staged writer 初始化
test/testcase/pbgz_block_stat_testcase.cpp   pbgz stats 表头/块统计/fast 模式/错误路径
test/testcase/pbgz_api_testcase.cpp          参数/状态/seek/index/拼接包
test/testcase/pbgz_hts_bridge_testcase.cpp   hts 桥 setter/index/seek/参数校验
test/testcase/portable_file_io_testcase.cpp 流式文件 IO 错误与边界
```
