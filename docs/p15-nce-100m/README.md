# P15.1 · NC-E 八节点分片写出

**写出阶段从 12.872 秒降至 3.607 秒，耗时减少 72.0%。本次端到端计时反而增加 35.163 秒。** 两次运行的计算时间差异很大，不能据此得出端到端加速比或分片模式的强扩展效率。

NR 100M，s=0.90，cov=0.80，动态 SetCover。8 台 Xeon Platinum 8163，每台两进程，每进程占用一个 NUMA 域的 24 个物理核。复用 P14.1 的 CPU 程序和预读校验流程。本次只补跑一次分片输出，单文件参考为此前 [scan8](../p14-nce-100m/runs/scan8/run.log)。两次主机和时段不同，正式命令除输出及临时路径外只增加 [`--sharded-output`](runs/shard8/command.txt)。

| 指标 | P14.1 单文件 | P14.1 分片 |
|---|---:|---:|
| 输入，秒 | 3.116 | 3.319 |
| LSH，秒 | 45.437 | 63.402 |
| 最终聚类，秒 | 41.475 | 67.711 |
| 写出，秒 | 12.872 | 3.607 |
| 端到端，秒 | 103.276 | 138.439 |
| 有效输出速率，GB/s | 1.74 | 6.21 |

输出正文合计 22,396,546,179 字节。速率按正文总字节数除以程序的 POSIX Write Time 计算，包含名称获取、解码、格式化、进程间汇聚、写入和关闭文件。程序没有单独测量持久化到存储介质的带宽。分片测试不包含额外拼接时间。

## 输出与计算

单文件模式由 rank 0 接收其他进程的文本并写出。本次 MPI 网格为 1×16，分片模式由同节点两个进程在本机汇聚，8 个节点各写一个 TSV 分片和一个 FASTA 分片。下游可以按清单消费分片，要求两个单文件时还需考虑合并成本。

[主程序](../../src/main.cpp#L861)在聚类结束后调用输出函数。LSH 和最终聚类分别多用 17.965 秒和 26.236 秒，发生在写出之前。两个运行都保留了并行扫描。逐进程的 LSH 桶验证统计显示，rank 6～11 在 ib0305、ib0307、ib0308 上耗时 32.22～37.28 秒，对应的历史值为 20.90～22.11 秒。各进程的 worker_dp_tasks 与上次相同。最终聚类局部计算的中位数只从 32.83 增至 33.58 秒，最大值从 37.29 增至 62.92 秒。现有记录无法确认硬件、调度或其他因素各占多少，也不能认定最终聚类最慢的是同一组进程。

[单文件计时](../p14-nce-100m/runs/scan8/run.log) · [分片计时](runs/shard8/run.log) · [计时对照](runs/compare.csv) · [进程绑定与资源使用](runs/shard8/placement.csv)

## 核验

[验证程序](../../tools/p15/verify_shards.py)读取 [TSV 清单](runs/shard8/tsv-manifest.txt)和 [FASTA 清单](runs/shard8/fasta-manifest.txt)，逐片复核顺序、记录边界和字节数，按清单顺序直接与保留的 48 核纯 OpenMP 输出逐字节比较，未生成额外的合并文件。100,000,000 条 TSV 记录和 56,924,601 条 FASTA 记录全部一致。10 轮计数和最终 55,926,661 个连通分量均匹配。两个字节流的摘要和轮次汇总也与 P14.1 单文件核验记录完全相同。

[各片核验](runs/shard8/parts.log) · [完整摘要](runs/shard8/parity.log) · [逐轮记录](runs/shard8/cc.csv) · [输入校验](runs/inputs.sha256) · [作业状态](accounting.txt)

## 复现

从 [P14.1 运行环境](../p14-nce-100m/method.md)启动，保留原始 OpenMP 输出目录链接和 `runs/scan8/parity.log`。在该目录下新建 `shard8`，放入 [运行脚本](shard8.sbatch)、[核验脚本](verify.sbatch)、[verify_shards.py](../../tools/p15/verify_shards.py) 和 [verify.py](../../tools/p12/verify.py)。选择和基线同型号的 8 台机器。

```bash
job=$(sbatch --parsable shard8/shard8.sbatch)
sbatch --dependency=afterok:"$job" --kill-on-invalid-dep=yes shard8/verify.sbatch
```

首次提交 5038124 分配到不同 CPU 型号，整机预检退出，未运行聚类。随后选取 8 台 Xeon Platinum 8163，5038125 完成计时，5038127 在单节点完成核验。命令记录中的实验根目录用 `$PWD` 表示。
