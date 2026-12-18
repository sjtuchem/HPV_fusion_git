# Target/3.Analysis — 纯靶向融合汇总与网页报告

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| Target/3.Analysis · 断点汇总 | `TARGET_ANALYSIS_WORKERS=24` | 最多 24 个工作进程 |

工作进程数取配置值和样本数中的较小值。当前 `config.sh` 默认设为 24。若旧配置缺少该变量，当前启动脚本回退到 4。后续汇总和报告依次执行。

在项目根目录运行下例可临时调整本次任务。

~~~bash
TARGET_ANALYSIS_WORKERS=8 bash Target/3.Analysis/00_run_analysis.sh
~~~

汇总 `Target/2.HPV-target` 的常规 v5 断点与 HPV16:226 专项候选，生成纯靶向 TSV 与交互式 `index.html`（完全独立，不依赖 RNA-seq）。

## 运行方式
```bash
TARGET_RESULT_DIR=/path/to/2.HPV-target/fusion \
OUT_DIR=/path/to/3.Analysis \
bash Target/3.Analysis/00_run_analysis.sh
```

## 查看任务进度

第 1 步默认按样本最多开 24 个工作进程，可用 `TARGET_ANALYSIS_WORKERS=16 bash Target/3.Analysis/00_run_analysis.sh` 在启动前调整。日志中的 `[ANALYSIS WORKERS] ... for N samples` 给出样本总数。每条 `样本名 数字` 记录代表一个样本已写入汇总，数字为该样本的断点条数。可从项目根目录查看：

```bash
log=$(ls -t Target/result/3.Analysis/run_target_analysis_*.log | head -n 1)
awk '/^\[ANALYSIS WORKERS\]/{n=$5; active=1}
     /^\[STEP [23]\/3\]/{active=0}
     active && NF==2 && $2~/^[0-9]+$/{done++}
     END{if(n) printf "断点表已汇总 %d / %d，剩 %d\n",done,n,n-done}' "$log"
tail -n 8 "$log"
```

样本进度归零后，还有 226 汇总和 HTML 渲染，最终看 `All done.` 与 `HTML Report`。

## 主要输出
- `index.html`：交互式纯靶向报告（含 v5 reads / 独立片段 / 校正 UMI 及 226 专项片段 / 226 专项校正 UMI）
- `Target.MAIN.tsv`：通过 MAIN 门槛（独立片段 ≥ 3、校正 UMI ≥ 2）的合并靶向断点
- `Target.merged.breakpoints.tsv` / `Target.50bp.tsv`：全量 50 bp 合并靶向断点
- `Target.v5.breakpoints_50bp.tsv`、`HPV16_226.all.events.tsv`、`HPV16_226.sample_summary.tsv`：可直接交给根目录 `Compare/` 做可选的跨平台比对
