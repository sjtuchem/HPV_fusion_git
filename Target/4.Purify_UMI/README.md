# Target/4.Purify_UMI — MAIN 事件跨样本 UMI 污染核查与再筛选

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| Target/4.Purify_UMI · UMI 提取（可选） | `PURIFY_UMI_WORKERS=16` | 最多 16 个工作进程 |

在项目根目录运行下例可临时调整本次任务。

~~~bash
PURIFY_UMI_WORKERS=8 bash Target/4.Purify_UMI/00_run_purify_umi.sh
~~~

在 `Target/3.Analysis` 生成 `Target.MAIN.tsv` 之后运行本模块，逐一核查同一融合断点在多个样本间是否存在 UMI 共享/交叉污染（同时覆盖常规 v5 和 HPV16:226 引物专项的质量感知校正 UMI），并生成交互式离线网页报告供动态调节共享比例阈值进行再筛选。

## 快速运行

在仓库根目录或本目录下直接运行（默认读取 `Target/result/3.Analysis/Target.MAIN.tsv` 与 `Target/result/2.HPV-target/fusion/`，结果输出到 `Target/result/4.Purify_UMI/`）：

```bash
cd Target/4.Purify_UMI
bash 00_run_purify_umi.sh
```

常用环境变量覆盖示例（如临时换门槛或指定其他结果目录）：

```bash
DEFAULT_MAX_SHARED_PCT=10 \
DEFAULT_MATCH_MODE=umi_only \
bash Target/4.Purify_UMI/00_run_purify_umi.sh
```

## 高并行运行

在项目根目录启动，默认最多并行提取 16 个样本的 UMI，可用 `PURIFY_UMI_WORKERS` 调整。后续跨样本比较和报告输出由主进程执行。用 `PURIFY_UMI_WORKERS=1` 可串行运行。

```bash
nohup env PURIFY_UMI_WORKERS=16 bash Target/4.Purify_UMI/00_run_purify_umi.sh \
  > purify_umi.nohup.log 2>&1 &

tail -F purify_umi.nohup.log
```

## 查看任务进度

`[PURIFY EXTRACT] workers=16 samples=N` 给出实际进程数和待提取总样本数；总数来自 `Target.MAIN.tsv` 中需要提取 UMI 的样本。每完成一个样本就打印 `[PURIFY PROGRESS] ... done=已提取/总数 remaining=剩余`，包括仍在运行的样本在内，剩余数会逐个减小。`remaining=0` 后看 `[PURIFY STAGE]` 确认正在比较或写报告，看到 `All done.` 和 `HTML Report` 代表这个任务完成。

若前台启动或忘记重定向日志，可读 `Target/result/4.Purify_UMI/run_purify_umi_*.log` 中**本次**运行的文件。

## 输出文件说明

- `index.html`（配套 `app.js`、`style.css`）：交互式离线网页。支持滑块/输入框实时调节 **最大允许共享 UMI 比例 (%)**（默认 `≤ 20%` 保留，`> 阈值` 剔除）、切换 UMI 匹配口径（`umi_only` 跨 A/B 管 vs `tube_umi` 严格同管）、按共享比例/角色筛选排序，点击样本名展开同断点全部样本横向对比，并支持**一键按当前网页阈值导出新的 `Target.MAIN.purified_le<pct>pct.tsv`**。
- `Target.MAIN.umi_contamination.tsv`：全量 MAIN 事件的 UMI 共享审计表（原 `Target.MAIN.tsv` 全部列 + 共享 UMI 数、独有 UMI 数、共享比例、主供体/污染受体角色、最强共享对端、`purify_status` 等）。
- `Target.MAIN.purified.tsv`：按 `config.sh` 默认阈值筛选保留的 `PASS` 子集。
- `Target.MAIN.umi_shared_pairs.tsv`：发生 UMI 共享的 `(断点, 样本A, 样本B)` 配对明细表。
- `umi_purify_summary.json`：各默认门槛下的统计汇总 JSON。

## 自测

```bash
python3 Target/4.Purify_UMI/99_self_test.py
```
