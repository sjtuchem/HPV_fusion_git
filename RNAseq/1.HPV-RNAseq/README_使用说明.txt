newRNAseq 5.2.0-RNA-circular

输入是一个已拼接的 FASTQ.gz。每条完全相同的序列只参加一次比对，
同时保留它在输入 FASTQ 中出现的次数。RNAseq 流程不需要原始 R1/R2，
不提取 UMI，也不执行 targeted library 的技术盒识别、剪切和 rescue 重比对。

服务器单样本试跑
----------------
把整个 newRNAseq 文件夹上传到自己的服务器目录，然后执行：

    source /data2/huangqh/miniconda3/etc/profile.d/conda.sh
    conda activate hpv-exact
    cd /data2/huangqh/HPV_all_version/newRNAseq
    bash run_tissue2.sh --check
    bash run_tissue2.sh

默认读取 sample.list 中编号 2 的 RNAseq 数据：

    /data2/lindf/project/HPV_project/20260317_测试集_国妇婴组织RNAseq数据/step1_HPV_alignment/2/merged_fastq/lib2_merged.fastq.gz

默认输出到：

    /data2/huangqh/HPV_all_version/runs/newRNAseq/result/Tissue2_RNAseq/

--check 检查工具、FASTQ 和参考文件的可读性。正式运行才校验 FASTQ 压缩流。
终端会显示 1/7 到 7/7 的步骤，整份日志也写到 logs/Tissue2_RNAseq.pipeline.log。
STAR 运行中可查看 work/star/Tissue2_RNAseq.Log.progress.out。

如需用之前靶向建库的 2A+2B 做兼容性试跑，可显式选择它的 qc1 FASTQ。
这份输入仍是靶向建库数据，结果按 merged reads 和不同序列计数。

    export TISSUE2_SAMPLE=Tissue2_Targeted
    export TISSUE2_FASTQ='/data2/lindf/project/HPV_project/20260831_国妇婴组织样本_靶向建库_数据分析/On_target_rates/result/03_fastp/Tissue2_qc1.fastq.gz'
    bash run_tissue2.sh --check
    bash run_tissue2.sh

参考和参数
----------
config.sh 中可通过同名环境变量覆盖 HPV_REF、STAR_INDEX、GENE_BED、
RESULT_DIR 和 THREADS_PER_SAMPLE。单样本入口只运行一个样本，默认 2 线程。
HPV 的原始 BWA 索引从参考目录读取；旋转参考的索引在样本 work 下临时构建。

BWA 分别比对原始参考和中点旋转参考。旋转参考只贡献跨原始首尾的比对；
候选表中的跨界区间允许超过参考长度，最终 HPV 断点折回原始 1-based 坐标。
候选默认保留所有达到预筛的 HPV 比对。HPV_ALIGNMENT_MODE 还支持
best_score_ties、near_best（默认 AS 差值 5）和 legacy_primary_only。
相同序列与同一事件的多条比对只贡献一次；一条序列可支持多个候选事件。
MIN_HPV_MAPQ 默认为 0，设为正数会把低于该阈值的证据移出高置信计数。

STAR 接收候选整条序列与去重后的左右侧翼。长度阈值使用 CIGAR、MD/NM
解析得到的精确匹配碱基数；HPV_MIN_IDENTITY 和 HUMAN_MIN_IDENTITY 默认 0.98。
最终证据的 *_match_bases 是原有的 CIGAR 统计字段，*_effective_match_bases
是当前用于筛选的精确匹配长度。

输出
----
work   折叠后的 FASTA、候选 HPV 比对、STAR 查询及 BAM
audit  HPV 比对审计和断点证据（含筛选失败的部分断点证据）
final  事件、位点、读段支持和序列表
logs   主日志、步骤日志、运行清单和独立验证报告

查看最终序列请打开 final/<样本名>.fusion_unique_sequences.final.tsv.gz，
其中 sequence 列为输入序列。final/<样本名>.fusion_evidence.final.tsv.gz
的 hpv_reference_view 字段标识保留证据来自 original 或 rotated_origin。


V5 通用比对审计与无方向断点表
---------------------------
新版保留原来的方向特异事件和 main.tsv 排序。新增
final/<样本名>.fusion_events.breakpoint_merged.tsv。合并键使用样本、
HPV 分型及 accession、HPV 和人端的精确坐标及两端参考 breakend side。
反向互补读段的测序链和 query_orientation 不参与合并。同一坐标不同
breakend side、不同 HPV accession、或不同精确坐标仍分别报告。
member_event_ids、member_directions 和 direction_count 可追溯原事件。

从全部合格证据按断点归并，各长度档独立计算数据。不同序列数按分析
sequence_id 求并集，reads 按原始序列 ID 去重后累加。反向互补的不同
FASTQ 序列仍各自贡献实际支持。每档按同一套 reads 和序列数门槛重新分级。
result_tier 使用 PRIMARY_THRESHOLD 档，只有较短档支持时为 BELOW_PRIMARY。
筛 result_tier=MAIN 可查看合并后的主结果。
hpv_mapq_strict 字段用 STRICT_HPV_MIN_MAPQ（默认 20），排除 MAPQ 255，
与常规支持并列报告。

已完成的 5.1 或 5.2 样本可以直接补表，只需要完成标记、清单和 audit 证据：

    python3 06_merge_breakpoint_results.py /path/to/result/Tissue2_RNAseq

若目标 TSV 已存在，使用 --output 新路径。此命令只新建合并表。
若要重新运行 5.2 全流程并生成新增的比对审计，请设一个新的 RESULT_DIR；
旧版的签名不能用作 5.2 断点续跑。

比对证据表新增 HPV AS 竞争类型列表、位置置信度、连接点 gap 序列与两端
连续精确匹配长度、以及 FULL Human primary/相容联合覆盖/最优链覆盖。
ENABLE_JUNCTION_ANCHOR_FILTER 和 ENABLE_FULL_HUMAN_UNION_FILTER 默认关闭，
可用于对照。原始和中点旋转 HPV 参考仍为默认。结果的 finalize_metrics.json
记录汇总阶段分段计时和进程峰值内存。

可选的 10_audit_competition.py 用候选的两端与完整序列检测替代比对。
11_audit_breakpoints.py 使用与 STAR 索引一致的人参考 FASTA 和已有 .fai，
在精确零 gap 连接边界报告局部等价断点。两者读取 5.2 的 audit/strict
证据及 work 中的 unique_sequences.tsv.gz，可用 --help 查看参数。

主事件表的代表性断点序列
========================
新生成的 fusion_events.main.tsv 在末尾增加代表序列、事件 ID、剪切类型
及该代表序列在当前事件中通过主长度档的 reads 数，也列出左右两段和 gap。
从一条实测分析序列截取连接点两侧各最多 30 bp，中间保留实际 gap。
代表序列优先选零 gap，其次选两端连续精确锚点较长者，再按支持量排序。
完整序列通过 representative_sequence_id 到 fusion_unique_sequences.final.tsv.gz
的 sequence 列查看。没有可核查坐标时状态为 QUERY_COORDINATES_UNAVAILABLE。
方向性 main 表按原查询方向显示。合并断点表统一显示为 HPV → HUMAN；
junction_display_reverse_complemented 表示是否为展示转换了序列方向。
只有低于主长度档的证据时，合并表不选代表序列，状态为 NO_PRIMARY_EVIDENCE。

## 补回未拼接 R2

旧 `lib*_merged.fastq.gz` 是 PEAR 拼接成功的序列加未拼接 R1。
在本包目录，用 `prepare_r2_fastq.py` 生成新输入。只需要准备一次，
两种分析都可以读取输出的 `<样本>.r1_r2.fastq.gz`。

有同一次 PEAR 的 forward 和 reverse 文件时：

```bash
python3 prepare_r2_fastq.py --sample 2 --out-dir /path/to/rna-r2/2 reuse \
  --legacy-merged /path/to/lib2_merged.fastq.gz \
  --unassembled-forward /path/to/lib2.unassembled.forward.fastq.gz \
  --unassembled-reverse /path/to/lib2.unassembled.reverse.fastq.gz
```

程序核对旧 FASTQ 尾部和 forward 文件的 ID、序列及质量，再逐条核对两端 ID。
默认 reverse 文件为 PEAR 默认转向后的 R2。若生成它时用了 PEAR `-k`，
或该文件保存的是原始 R2 方向，补充 `--r2-orientation raw`。

未拼接文件已删除时，用原始 R1/R2 重跑 PEAR：

```bash
python3 prepare_r2_fastq.py --sample 2 --out-dir /path/to/rna-r2/2 rebuild \
  --raw-r1 /path/to/sample2_R1.fastq.gz --raw-r2 /path/to/sample2_R2.fastq.gz \
  --threads 4
```

`rebuild` 默认使用已安装 PEAR 的参数。若需与旧流程尽可能保持一致，
先核实上游命令，再用 `rebuild --help` 中的参数覆盖。两种模式都只补入未拼接的
R2，已拼接片段只保留一条 assembled 记录。原始 R2 不能直接整份追加到旧输入。
输出附带 `input_summary.json`，记录分来源计数；补回的 R2 带
`|RNA_UNASSEMBLED_R2` 标记。若要独立比对仅补回的 R2，在模式名前加入
`--write-r2-only`，另外生成 `<样本>.recovered_r2.fastq.gz`。

使用新的结果目录分析：

```bash
RESULT_DIR=/path/to/RNAseq_R2_results bash 00_run_one_logged.sh 2 /path/to/rna-r2/2/2.r1_r2.fastq.gz
```

批跑时复制样本清单，把第二列换成已准备好的新 FASTQ，再传给批量入口。

查看任务进度
------------
在项目根目录运行 `tail -F RNAseq/1.HPV-RNAseq/rnaseq.nohup.log`；跑整条链时改看 `rnaseq_all.nohup.log`。
本阶段的 `[SAMPLES]` 是本批总数，`[BATCH LOG]` 是本批日志目录。查看该目录下的 `parallel.joblog`，
第 7、8 列均为 0 的任务数就是已成功数（含通过校验的复用）。总数减去已成功数，是仍未成功的样本数。
区分正在运行与失败时，使用根目录 README.md 的「查看任务进度」命令。
日志出现 `[DONE] All listed samples are COMPLETE_PASS` 表示整批成功。
