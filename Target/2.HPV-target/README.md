# hpv-target

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| Target/2.HPV-target · 比对 | `PARALLEL_JOBS=8` `THREADS_PER_SAMPLE=2` | 8 × 2 = 16 比对线程 |

按批处理入口计算，`PARALLEL_JOBS` 控制同时处理的样本数，`THREADS` 或 `THREADS_PER_SAMPLE` 控制每个样本的工具线程数。两者相乘可估算满载线程数。实际占用还取决于待处理样本数、辅助线程和磁盘读写。顺序执行时按最忙的阶段估算 CPU 需求。

在项目根目录运行下例可临时调整本次任务。

~~~bash
PARALLEL_JOBS=4 THREADS_PER_SAMPLE=4 bash Target/2.HPV-target/00_run_batch.sh
~~~

独立的靶向 UMI 融合分析包。每个样本先运行 v5 的常规融合流程，再运行 HPV16:226 引物专项。批处理并发执行不同样本。同一个样本的两个阶段顺序运行，使用同一组原始 R1/R2 和同一份合并输入。

## 批量运行

先激活有 Python 3、BWA、STAR、samtools、gzip 和 GNU Parallel 的环境。按 `sample.list.template` 准备六列 TSV。默认要求 A、B 两管原始 R1/R2，以及由 `08_prepare_paired_input.py` 生成的配对输入（同时包含 PEAR 拼接的 `assembled`、未拼接 `R1` 与未拼接 `R2`，及配套的 `<sample>.paired_provenance.tsv.gz`，`REQUIRE_PAIRED_INPUT=1` 默认开启），外加服务器配置指向的 HPV、人源和注释参考。参考路径可以通过环境变量覆盖。

支持以下两种方式提供配对输入（任选其一，缺少配对文件、缺少 provenance 或缺少未拼接 R2 都会报错）：

**方式一：通过 `PAIRED_INPUT_ROOT` 指定配对目录**（目录下应有每个样本的 `<sample>.paired_input/<sample>.paired.fastq.gz` 和 `<sample>.paired_provenance.tsv.gz`，配置后自动取代 `sample.list` 中的 `merged_fastq` 列）：

```bash
cd Target/2.HPV-target
PAIRED_INPUT_ROOT=../result/1.OTR/02_paired_input \
RESULT_DIR=../result/2.HPV-target/fusion \
PARALLEL_JOBS=8 THREADS_PER_SAMPLE=2 \
bash 00_run_batch.sh ../result/1.OTR/hpv_target.sample.list
```

**方式二：直接按默认 `config.sh` 运行，或在 `sample.list` 中填写 `<sample>.paired.fastq.gz` 路径**（同目录自动识别 `<sample>.paired_provenance.tsv.gz`）：

```bash
cd Target/2.HPV-target
# 默认自动读取 config.sh 指定的 ../result/1.OTR/hpv_target.sample.list，输出到 ../result/2.HPV-target/fusion
bash 00_run_batch.sh
```

若确需兼容旧版仅含 `assembled + R1` 的 `*_qc1.fastq.gz`，需显式设置 `REQUIRE_PAIRED_INPUT=0`。

## 查看任务进度

在项目根目录执行 `tail -F Target/2.HPV-target/target.nohup.log`。整条链运行时，改看 `target_all.nohup.log`。最新一批的 `[SAMPLES]` 给出总数，`[HPV16:226 DONE]` 表示一个样本已完成 v5 和 226（含校验后成功复用）。例如在项目根目录运行：

```bash
log=Target/2.HPV-target/target.nohup.log
awk '/^\[SAMPLES\]/{n=$NF; done=0}
     n && /\[HPV16:226 DONE\]/{done++}
     END{if(n) printf "已完成 %d / %d，尚未成功 %d\n",done,n,n-done;
         else print "暂未进入样本批处理"}' "$log"
```

若要把失败和仍在运行的样本分开，按本批 `[BATCH LOG]` 查看[批次进度](../../README.md#查看任务进度)。`[DONE] All listed samples are COMPLETE_PASS` 表示整个批次成功。

### 运行时调整样本并发

`PARALLEL_JOBS` 给出启动时的样本并发数。新版会在日志里打印 `[PARALLEL JOBS FILE]`，指向本次批次的 `parallel_jobs.txt`。将下面的路径替换成这次日志里打印的实际路径，可以把该批次调整到 32 个样本槽位：

```bash
jobs_file=/path/from/PARALLEL_JOBS_FILE
tmp=$(mktemp "${jobs_file}.XXXXXX") &&
  printf '%s\n' 32 > "$tmp" && mv -- "$tmp" "$jobs_file"
```

填写大于零的整数。下一个样本任务结束时，GNU Parallel 会重读文件。调低时，已开始的样本会继续跑完。此操作只调整样本并发，单样本 `THREADS_PER_SAMPLE` 和已有结果签名沿用启动时的值。`[MAX ALIGN THREADS]` 只显示启动时的配置规模。

## 单样本运行

```bash
bash 00_run_one_logged.sh SAMPLE MERGED_FASTQ RAW_R1_A RAW_R2_A RAW_R1_B RAW_R2_B
```

## 结果与判定

- 常规融合在 `<sample>/final/`，保留 v5 的 BWA → STAR 流程、MAIN 等分层及 20／30／40／50 bp 支持列。
- 226 专项在 `<sample>/hpv16_226/fusion_events.primer_anchored.tsv`，同目录有支持证据和 JSON 汇总。专项检查原始 R1、R2 和拼接结果，按原始片段及 UMI 汇总。使用成对输入时，只从配对 FASTQ 补充已拼接记录，原始两端仍从原 FASTQ 检查。
- 专项按照参考验证过的 HPV16:226 引物和紧邻两枚 HPV 模板碱基判定，HPV 端无 30 bp 限制。人端默认要求至少 50 个有效精确匹配碱基，并保留原专项的人端质量要求。可用 `PRIMER_226_MIN_HUMAN_EXACT` 单独调整人端长度。专项结果属于引物锚定候选。
- 两套结果使用各自的证据口径，分别保存。同一个断点可能出现在两套结果中。批次汇总 `_batch_logs/<batch>/batch_summary.tsv` 同时列出常规分层计数和 `hpv16_226_candidates`。
- 重新执行时，常规流程与 226 专项都会按输入、脚本和参数签名复用同一结果目录内的已完成任务（`FORCE=1` 时强制重跑）。

## 两条流程共用 UMI 质量规则

常规流程与 226 专项都从原始 R1/R2 提取 UMI 和碱基质量。默认每位至少 Q20、平均至少 Q25。低质量 UMI 仅在满足同管、相差一位、片段支持量和差异位点质量要求时，可归入唯一合格父家族。常规事件的未校正 UMI 栏计质量合格的原始家族；校正后的家族数不增加。常规校正表在主判定档记录归入父家族的低质量成员，支持 reads 列保留通过质量过滤的原始 reads 数。

旧结果无法仅靠汇总 TSV 换算。保留旧结果时请使用新结果目录，并复用原有 PEAR 配对输入及原始双端 FASTQ。

## HPV 环状边界

常规融合默认将同一份 HPV FASTA 分别以原始视图和中点旋转视图进行 BWA 比对。旋转视图只补充跨原始参考首尾的比对，最终断点使用原参考的坐标。可用 `HPV_ROTATE_REFERENCE=0` 关闭旋转。若显式提供 `HPV_CIRCULAR_MANIFEST` 和对应的扩展 FASTA，则沿用扩展参考模式。

旋转视图及索引会在每个样本的 HPV 比对阶段临时生成。既有 PEAR 配对输入仍可复用。运行签名包含旋转模式，两个模式的比对中间结果不会混用。
