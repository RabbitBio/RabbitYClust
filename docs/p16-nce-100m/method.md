# P16 的实验设计和复现方法

## 取数窗口与调度

本次实验基于 `codex/p16-bucket-scheduling` 的 `a5c27d8`。两项改动可独立控制。P16.1 使用已有的 `--mpi-bucket-window-batches 1`，每个传输窗口只取一个计算批次。P16.2 增加 `--mpi-bucket-rotate`，容许同一个窗口的不同数据源并发返回。实现见[请求准备](../../src/mpi/sequence_rma.cpp)、[调度与完成处理](../../src/mpi/packed_sequence_service.cpp)和[内存与并发限制](../p13-sequence-rma.md#lsh-window-size-and-request-scheduling)。

| 运行顺序 | 子目录 | 每个窗口最多容纳的计算批次 | 发送方式 |
|---|---|---:|---|
| 1 | base | 8 | 数据所属进程编号升序 |
| 2 | small | 1 | 数据所属进程编号升序 |
| 3 | rotate | 8 | 轮转起点，交错发包，按完成情况回收请求槽 |
| 4 | both | 1 | 轮转起点，交错发包，按完成情况回收请求槽 |

轮转只作用于 LSH 的压缩序列正文。各进程先在有序列表中完成去重和缓存预算筛选，保留 65,536 条记录的目录分块。然后在整个窗口的所有分块中按数据所属进程维护游标。在本次双进程布局中，rank 0 从 rank 2 开始，rank 1 从 rank 3 开始，依次类推，跳过空目标。接收直接落在原位置。最多 8 个在途请求，发送和接收都完成后才复用槽位。所有进程独立安排发送，窗口间无需全局同步。

计算批次内仍保留完整的桶切片。验证使用同一份旧根快照，所有窗口完成后统一提交边和更新 CC。长度请求、未命中时的 RMA、最终聚类和分片写出沿用原路径。默认窗口上限仍为 8，轮转默认关闭。

## 正确性

1. 在 p3 上用 GCC 14 和 Open MPI 4.1.1 独立编译 CPU 版和 MPI 版，分别运行 CTest。[测试摘要](p3-checks.txt)包含两个可执行文件的摘要。[多进程测试](../../tests/test_sequence_rma.cpp)让每个进程从两个对端读取 131,080 条记录，跨三个目录块，逐条比对序列。另用两种构建运行 [check_shared_roots](../../tests/test_mpi_parity.py)，覆盖相似度 0.90 和 0.50 级联、强制 64 位 ID 和多分区。用 [check_overlap.py](../../tools/p16/check_overlap.py) 在 1 MiB 缓存下检查 3 个单进程组和 3 个双进程组。两组都要求每个进程实际启动并发验证，并对照独立 CPU 版的逐轮计数和完整文件摘要。
2. NC-E 复用 [P13 的独立 48 核 OpenMP](../p13-nce-100m/runs/omp/command.txt) 已保留的完整输出。P16 改动集中在 MPI 取数、选项解析与测试，纯 OpenMP 聚类逻辑未变。每组结束立即比对 10 轮计数和 8 个分片的清单。随后在单节点按清单顺序读取每个 TSV 与 FASTA 分片，逐块直接与 OpenMP 比对，同时检查记录边界、总字节数、摘要和 CC 不变量。详见[核验程序](../../tools/p15/verify_shards.py)。

## 计时

NC-E v5_192 的同一批 8 台 Xeon Platinum 8163，每台 2 个进程，每进程绑定 1 个 NUMA 域、24 个物理核，内存绑定同一域。固定 NR 100M、s=0.90、cov=0.80、cov-mode 0、cluster-mode 0。启用分片输入、每进程 1 GiB 远端序列缓存、打包传输、并发验证、Local CC、Final Clustering 并行扫描和分片写出。每组只运行一次。作业开头逐台校验输入，未清空系统缓存。程序总耗时含读入和写出，预检、作业启动与文件比对另计。

- 每进程有效取数带宽按 `bucket_bytes / Σfetch_s` 换算为十进制 MB/s，覆盖请求准备、传输与填充缓存。该指标受主机计算和通信共同影响。
- 掩盖比例取 `Σoverlap_s / Σfetch_s`。未掩盖取数取各进程 `fetch_s − overlap_s` 的平均值。窗口耗时先对同一进程累计计算时间与未掩盖的取数时间，再取最大值或中位数，无法从这些汇总恢复逐轮最慢进程。
- 程序打印的 Pull/Filter 还包含第一次提交边和 CC 等待。BandedSW 含 rank 0 的比对与第二次提交。Commit 和 LocalDP 最大值分别来自各进程累计值，可能属于不同进程，不能与上述时间相加。
- 以本批 8 节点对照衡量策略收益。单节点的 LSH 参考取自 [P14.1](../p14-nce-100m/strong-scaling.md)。若计算参考效率，使用 `225.430 / (8 × 本次 LSH 秒数)`，单节点未复测。分片写出的总耗时没有相同写出配置的单节点基线。

## 复现

在独立目录准备 `src/`、[P13 运行环境](../p13-nce-100m/)的 `env.sh`、`codec.cmake`、`asm/as`、`bind.sh`、`rank.sh`、`check-node.sh`、`db.sha256` 和本目录的三个作业脚本。确保 `asm/as` 可执行，`src/` 包含构建源码、测试和 `tools/p12`、`tools/p15`、`tools/p16`。将同一输入和 CPU 参照目录链接到 `100.aastore` 和 `omp-reference`，将已核验的 [P15 回执](../p15-nce-100m/runs/shard8/parity.log) 复制为 `reference-parity.log`。为四组独立输出预留至少 84 GiB，另计构建和临时文件。以下命令仅用于相同配置的 NC-E，提交前确认节点型号。

```bash
(cd src && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum) > source.sha256
build=$(sbatch --parsable build.sbatch)
skip=$(scontrol show hostlistsorted "$(sinfo -Nhp v5_192 -o %N | grep '^ic' | paste -sd , -)")
job=$(sbatch --parsable --dependency=afterok:"$build" --kill-on-invalid-dep=yes --exclude="$skip" run.sbatch)
sbatch --dependency=afterok:"$job" --kill-on-invalid-dep=yes verify.sbatch
```

在仓库根目录可从归档的四组日志重建汇总。汇总只检查运行配置、工作量与计时，完整文件核验依据单独的回执。

```bash
python3 tools/p16/compare.py docs/p16-nce-100m/runs
```
