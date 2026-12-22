# NC-E 100M 强扩展测量方法

## 固定条件

- 使用 `codex/p16-bucket-scheduling` 的 `f4fb3eefef9711ffcb45548ee2a41404418cf21d`。与之前的 P16.3 相比，[写出端](../../src/mpi/dist_pipeline.cpp)将单机连续编号的 MPI 进程也按共享内存域合写。此次每节点为 TSV、代表 FASTA 各写一片。原来单机两个进程会各写一片。四个规模均使用同一份 [MPI 可执行文件](binary.sha256)。另行编译不链接 MPI 的纯 OpenMP 版作正确性参考。
- 固定 NR 100M、35,989,776,510 个氨基酸，`-s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 --memory-limit 128`。同一份 [AAStore](db.sha256) 由所有节点在计时前逐文件校验。没有清空页缓存。读入时间包括程序装载数据，不用于估计冷启动磁盘性能。
- NC-E 的 `v5_192` 队列，每台机器有两颗 Xeon Platinum 8163，步进 4，48 个物理核，硬件线程数为每核 1。每个 MPI 进程绑定在一个 NUMA 域上，用该域的 24 个核并绑定本地内存。OpenMP 参考使用 48 核，两个域交错分配内存。预检核对 [CPU、指令集、拓扑、InfiniBand](check-node.sh)，[归档时](collect.py)再按 CPU 列表核对进程绑定与覆盖范围。见[各节点记录](runs/hardware.csv)和各组的 `placement.csv`。
- [编译](build.sbatch)使用 GCC 12.2、Intel MPI 2021.5 和 `-march=skylake-avx512`，禁用 CUDA。[作业](run.sbatch)启用 Local CC、并行分桶、打包取数、每进程 1 GiB 缓存、单批窗口、重叠取数、轮转请求、取数前剪枝、同步计时、最终聚类并行扫描及分片写出。单节点的两个进程用共享内存直接读序列，自然跳过远程序列窗口和对应的提前剪枝。多节点按需打包传输。所有规模一致地使用应用的自动路径选择。
- 每种规模独占所分配的节点，实测一次。各组物理主机可以不同，运行时间可能重合，网络和共享文件系统也可能受其他作业影响。这组结果不提供重复测量的置信区间。

## 各阶段时间

对每个阶段独立计算 `S(N) = T(1) / T(N)` 和 `E(N) = 100% × S(N) / N`。分母中的节点数 N 为 1、2、4、8。T(1) 始终取本轮单节点双进程该阶段实测时间。[strong.csv](runs/strong.csv) 的最后一列为 `T(N) − T(1)/N`，衡量该阶段相比理想线性扩展多用的秒数。

- 端到端取 [MPI Summary](../../src/main.cpp) 的 `Total Wall Time`。它在解析参数和初始化 MPI 后开始，从建立通信网格、读库计到两类输出关闭并同步。不含调度、预检、进程启动、MPI 退出和事后校验。未强制刷盘。各组的 `time.txt` 还包括启动和退出开销。
- 核心聚类取 `LSH Grouping + Final Cluster`。读入、核心聚类、写出和其余开销合计为端到端。其余开销根据差值计算，涵盖启动准备、统计、数据转换等，单项计时存在毫秒舍入。
- 程序摘要按 rank 0 的时间分解 LSH。Sort/Route 包含流式 Sketch、索引、重分布、排序、分桶及轮末处理。Sketch 单独报告各进程累计耗时的最大值，已经包含在 LSH 内。BandedSW 包含该进程的带状 DP 和第二次边提交。Pull/Filter 包含取数未掩盖部分、无空位比对、首次提交及等待、连通分量合并等。不能用后两项分别代表纯核时间或纯通信时间。
- [逐轮表](runs/rounds.csv)另按执行顺序汇总 rank 0 的准备与路由、主键排序、构桶、验证与 CC，合计为十轮用时。与程序摘要是同一段工作的两种分解，统计边界略有差别，不能交叉相加。
- [各进程表](runs/ranks.csv)以每个进程为单位累计 10 轮。按轮用首次提交入口归约的平均调用时间减去最短调用时间再累计，估计每进程因到达时间不同多等的时间。另按轮找出提交准备最慢的进程，计算它与平均进程的准备及 DP 时间差。两种估计受计时和网络波动影响，不直接代表可节省的墙钟时间。远程取数重叠率为所有进程累计交叠时间除以累计取数时间。详见 [P16.3 同步计时定义](../p163-nce-100m/method.md)。

## 正确性和复现

先在 p3 上跑 [MPI 测试和小输入分片检查](p3-checks.txt)。NC-E 上重新执行 48 核 OpenMP。用[完整核验作业](verify.sbatch)检查每个 MPI 规模，逐轮校验分桶、过滤、DP、合并、连通分量及最终聚类统计。按清单编号依次读取两类分片，逐块直接与纯 OpenMP 文件[比较每一个字节和记录边界](../../tools/p15/verify_shards.py)。同时记录 SHA-256。每组保留独立写出的文件。

复现时在独立目录准备 `src/`，其中包括编译源码、依赖、测试与验证脚本。按 [P13 环境](../p13-nce-100m/) 准备 `env.sh`、`codec.cmake`、`asm/as`、`bind.sh`、`rank.sh`，确保汇编器包装可执行。使用本目录的 `db.sha256`、`check-node.sh` 和三个作业脚本。将原输入链接到 `100.aastore`，将[上次已验证的摘要](../p163-nce-100m/runs/prune/parity.log)复制为 `reference-parity.log`，供附加检查。五份独立输出约需 104.3 GiB，另计构建和临时文件。[源码清单](source.sha256)记录提交编译时的快照。用于离线分析的 `tools/p16/strong_scaling.py` 后续增加了逐轮计时分解，不参与编译或计时。

以下为原队列上等效的提交顺序。需根据当时的硬件分区确认排除列表。本次排除 `ic` 区的步进 5 节点。8 节点和核验作业在排队时分别增加最短 7 分钟、8 分钟的回填选项，Slurm 可在资源空档内调度同一个作业。

```bash
(cd src && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum) > source.sha256
skip=$(scontrol show hostlistsorted "$(sinfo -Nhp v5_192 -o %N | grep '^ic' | paste -sd , -)")
build=$(sbatch --parsable --exclude="$skip" build.sbatch)
jobs=()
for spec in '8 mpi 12' '4 mpi 14' '1 mpi 25' '2 mpi 18' '1 omp 30'; do
    read -r n mode minutes <<< "$spec"
    extra=()
    if [[ "$n" == 8 ]]; then extra=(--time-min=7); fi
    id=$(sbatch --parsable -N "$n" --job-name="ycs-$mode$n" --time="$minutes" \
        --dependency=afterok:"$build" --kill-on-invalid-dep=yes --exclude="$skip" "${extra[@]}" run.sbatch "$mode")
    jobs+=("$id")
done
sbatch --time-min=8 --dependency=afterok:$(IFS=:; echo "${jobs[*]}") --kill-on-invalid-dep=yes verify.sbatch
```

在仓库根目录可以从归档的日志重新计算时间、效率和 SVG。完整输出比对需保留 NC-E 上的原文件。

```bash
python3 -B tools/p16/strong_scaling.py docs/p163-strong-100m/runs
python3 -B tools/p16/plot_scaling.py docs/p163-strong-100m/runs
```
