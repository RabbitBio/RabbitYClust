# NC-E 上的 P14.0 与 P14.1 实验设计

实验要区分两个问题。第一，慢进程的耗时主要增加在哪个环节。第二，只改变进程内查询调度后，4→8 节点的最终聚类和端到端加速比分别如何变化。

## 对照

P13 的 [CPU 源码版本](../p13-nce-100m/revision.txt) 已包含并行扫描和详细计时。全程复用同一 [MPI 可执行文件](../p13-nce-100m/binary.sha256)。没有改默认开关、连通分量分配权重、候选集合、中心选择或输出顺序。

4 和 8 节点各自使用一批独占机器，在同一批机器上按下表顺序运行四次。两个规模的作业并行提交，使用不同的计算节点，网络和共享文件系统可能存在竞争。每次从原始 AAStore 输入开始，完整执行并写出到独立目录。

| 顺序 | 目录前缀 | 相对 P13 的附加参数 | 用途 |
|---:|---|---|---|
| 1 | base | 无 | 同机复测 P13 基线 |
| 2 | scan | `--mpi-basin-parallel-scan` | P14.1 正式计时 |
| 3 | prof-scan | `--mpi-basin-parallel-scan --mpi-basin-profile` | P14.1 逐进程诊断 |
| 4 | prof-base | `--mpi-basin-profile` | P14.0 逐进程诊断 |

补齐曲线时，1 和 2 节点分别提交独占作业，只运行第 2 行的 scan 配置。两个作业并行，使用同一分区的不同计算节点。完整 P14.1 强扩展曲线使用 scan1、scan2、scan4、scan8，P13 对照使用之前的 mpi1、mpi2、mpi4、mpi8。两个版本各自用单节点 MPI 计时作基准，OpenMP 48 核只用于结果核验。只有 4、8 节点另有同机的 P13 复测。各配置每个节点数只做一次正式计时。

- 规模固定为 NR 100M，35,989,776,510 个残基。NC-E 的 v5_192 队列，每台双路 Xeon Platinum 8163，2 个 MPI 进程各占一个 NUMA 域，每进程 24 个物理核，本域内存绑定。OpenMP 使用 `close` 和 `cores`，关闭动态调线程。
- [正式命令](balance.sbatch)沿用 [P13 命令](../p13-nce-100m/run.sh)，包括 `-s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 --memory-limit 128`、分片输入、打包取数、1 GiB 远程缓存、局部 CC 和桶处理重叠。P13 已启用的 LSH 取数统计在四组全部保留。
- 1 节点的 2 个 MPI 进程可直接访问共享内存中的全部输入分片，自动跳过远端准备。2、4、8 节点使用分片输入与打包通信。单节点没有 `BasinPrepare` 时间，使用单节点作分母的相应比值留空。
- 计时前在每台机器校验[四个输入文件](../p13-nce-100m/db.sha256)。未清空页缓存，输入时间不代表冷读。程序总时间含输入和两份文件的写出，排队、启动、预检和文件比对在外。外部 `srun` 计时另存。
- 完整曲线的累计加速比为 T₁/Tₙ，效率为 T₁/(n Tₙ)。节点翻倍时，相邻加速比为前一规模耗时除以当前耗时，效率为该比值除以 2。4→8 节点配对实验中的耗时降幅以同批机器的 base 为分母。[历史 P13](../p13-nce-100m/strong-scaling.md) 单列作参照。反序诊断可以检查趋势，无法提供重复正式计时的置信区间。

## 并行边界

[负载调度](../../include/yclust/mpi/basin_schedule.hpp)继续以成员数为权重分配完整连通分量。动态 SetCover 的[中型分量](../../src/engine/pipeline.cpp#L4525)包含 17～16,383 个成员。负责分量的线程沿用原顺序选择中心、建索引。索引就绪后，[并行扫描](../../src/cluster/greedy_clusterer.cpp#L2028)按成员顺序拆成连续区间，使用当前线程组的 OpenMP 任务执行查询。区间数量取成员数除以 8、总残基数除以 8,192、线程数两倍三者的最小整数值，小于 2 时沿用原路径。每块使用独立缓冲，完成后按区间原序汇合，后续去重、DP 和 SetCover 沿用原逻辑。没有跨进程转移分量。

## 如何读计时

1. `Final Cluster Time` 为整个最终聚类阶段。正式日志中的 `BasinCompute` 只覆盖各自进程的局部细化，跨分批窗口累加。最大值与中位数的差描述进程间长尾，不能直接当作可回收的秒数。`BasinPrepare` 为细化外侧的序列准备。各阶段最大值未必来自同一进程。
2. [诊断日志](../../include/yclust/mpi/basin_shards.hpp#L41)的 `compute_s` 在局部细化计时器外层采集，分为巨型、中型、微型三档。`prepare_s` 属于中型档，含建图、星形检查、索引查询和部分无空位比对。它与外层取数计时范围不同。评估瓶颈时按同一进程查看各项，另看执行扫描前后最慢进程是否发生变化。
3. `prepare_tail_s` 等[收尾差](../../include/yclust/align/dp_metrics.hpp#L15)是每批线程最后一次记录距最晚记录的平均差，再跨批累加。它已包含在对应环节中，无法准确换算成浪费的 CPU 时间。`scan_assisted / scan_members` 仅针对进入拆块的成员。诊断记录的 CPU 秒含进程内服务线程。
4. DP 次数、实际计算单元格数与 SIMD 发射单元格数口径不同。实际访问含筛选和重试，SIMD 发射量还受装包效率影响。结果一致性依据完整文件与逐轮计数判定。

## 复核

[运行脚本](balance.sbatch)在每次完成时检查 10 轮计数和输出大小。[验证作业](verify.sbatch)在多节点作业释放后调用 [verify.py](../../tools/p12/verify.py) 分块逐字节比较 TSV 和代表 FASTA，验证最终簇数、DP 计数、快速星形分量数和 CC 不变量，并与 P13 保存的文件摘要对照。参照文件是同一源码独立编译的[纯 OpenMP 48 核运行](../p13-nce-100m/runs/omp/command.txt)保留的两份完整输出。未重新运行 OpenMP。

完整的两条曲线写入 [strong.csv](runs/strong.csv)，其中 scan 指 P14.1，p13 指原始 P13。原有 [scaling.csv](runs/scaling.csv) 延续 4→8 节点配对实验的口径，base 仅指 4、8 节点同机复测的 P13。

在仓库根目录用下列命令从归档日志和校验记录重建统计表及图。大文件只在 NC-E 核验。第一个脚本仅依赖 Python 标准库，第二个需要 Matplotlib。

```bash
python3 tools/p14/balance.py docs/p14-nce-100m/runs
python3 tools/p14/plot.py docs/p14-nce-100m/runs
```

## 在 NC-E 准备运行目录

使用新目录，将 [P13 实验目录](../p13-nce-100m/)的 `env.sh`、`bind.sh`、`rank.sh`、`check-node.sh`、`source.sha256`、`binary.sha256`、`db.sha256` 及本目录的两份 sbatch 脚本放入其中。链接预先编译好的 `mpi` 和 `omp` 目录、对应源码树 `src` 及输入 `100.aastore`。将原始 OpenMP 运行目录（包含两份完整输出、run.log 和 sizes.txt）链接为 `omp-reference`，复制 [P13 核验记录](../p13-nce-100m/runs/mpi4-parity.log)为 `reference-parity.log`。单独保留每组写出文件时，4、8 节点的八组输出约占 166.9 GiB，1、2 节点的两组另占 41.7 GiB。

```bash
# 补齐单节点与双节点。可在已包含 4、8 节点记录的目录中运行。
one=$(sbatch --parsable --job-name=ycp14-1 -N1 balance.sbatch)
two=$(sbatch --parsable --job-name=ycp14-2 -N2 balance.sbatch)
sbatch --dependency=afterok:"$one":"$two" --kill-on-invalid-dep=yes verify.sbatch --scan12
```

仅在需要重现完整 4、8 节点配对实验时使用下列命令，目标目录不能已有这两个规模的运行记录。

```bash
four=$(sbatch --parsable --job-name=ycp14-4 -N4 balance.sbatch)
eight=$(sbatch --parsable --job-name=ycp14-8 -N8 balance.sbatch)
sbatch --dependency=afterok:"$four":"$eight" --kill-on-invalid-dep=yes verify.sbatch
```

当前脚本对 1、2 节点新增单独运行和核验路径，4、8 节点的原始脚本可在提交 `64cdca1` 查阅。归档时把运行命令中的实验目录替换为 `$PWD`。每次运行的逐进程亲和性、内存绑定和资源使用记录合并到该组的 `placement.csv`。从集群原始目录生成统计表时会重新读取逐进程文件。
