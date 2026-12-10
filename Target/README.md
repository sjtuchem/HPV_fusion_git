# Target — 靶向建库 UMI HPV 融合分析独立套件

完全独立的靶向建库分析流程（不依赖、不引用 `RNAseq/` 中的任何代码），各阶段默认把运行产物输出到 `Target/result/`。

| 目录 | 作用 | 默认结果目录 |
| --- | --- | --- |
| `0.Prepare` | 自动扫描靶向原始目录（不依赖 `.xlsx`），配对 A/B 管并填入 `1.OTR/samples.tsv` | — |
| `1.OTR` | PEAR 拼接 + On-target rate 统计 + 生成 `paired_input` 与 `hpv_target.sample.list` | `Target/result/1.OTR/` |
| `2.HPV-target` | 靶向 UMI 融合检测（常规 v5 环状参考 + HPV16:226 引物锚定专项） | `Target/result/2.HPV-target/fusion/` |
| `3.Analysis` | 纯靶向汇总与交互式网页报告（`Target.MAIN.tsv`、`Target.merged.breakpoints.tsv`、`index.html`） | `Target/result/3.Analysis/` |
| `4.Purify_UMI` | 核查 `Target.MAIN.tsv` 跨样本 UMI 共享/污染，生成交互式阈值调节网页与再筛选 MAIN TSV | `Target/result/4.Purify_UMI/` |

## 快速运行

```bash
source /data2/huangqh/miniconda3/etc/profile.d/conda.sh
conda activate hpv-exact
export LC_ALL=C

# 1. 自动扫描并更新 Target/1.OTR/samples.tsv（先 --dry-run 预览；已有旧样本时用 --append 或 --overwrite）
bash Target/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Cell/libExpression \
    --overwrite

# 2. 在 1.OTR 确认 config.sh（尤其是 RAW_DIR 与线程数）后运行
cd Target/1.OTR
nohup bash 00_run_all.sh > otr.nohup.log 2>&1 &

# 3. 完成后运行 2.HPV-target（默认自动读取 Target/result/1.OTR/hpv_target.sample.list）
cd ../2.HPV-target
nohup bash 00_run_batch.sh > target.nohup.log 2>&1 &

# 4. 生成纯靶向汇总与交互式网页 Target/result/3.Analysis/index.html
cd ../3.Analysis
bash 00_run_analysis.sh

# 5.（可选）核查 MAIN 事件跨样本 UMI 共享/污染并生成交互式再筛选网页 Target/result/4.Purify_UMI/index.html
cd ../4.Purify_UMI
bash 00_run_purify_umi.sh
```

> **注意**：第 2 → 3 → 4 步必须**等上一步跑完再执行下一步**（切勿把带 `&` 的命令同时贴进去一起跑）。如果不想守着等，可以在第 1 步扫描并核对好 `Target/1.OTR/config.sh` 里的 `RAW_DIR` 后，在仓库根目录用一条后台命令顺序串联第 2 → 3 → 4 步：
>
> ```bash
> nohup bash -c '
>   set -euo pipefail
>   export LC_ALL=C
>   bash Target/1.OTR/00_run_all.sh
>   bash Target/2.HPV-target/00_run_batch.sh
>   bash Target/3.Analysis/00_run_analysis.sh
> ' > target_all.nohup.log 2>&1 &
> ```
>
> 说明：`1.OTR` 与 `2.HPV-target`（含常规 v5 和 HPV16:226 专项）均支持按输入签名自动 `[SKIP]` 断点续跑，且默认强制保留全部原始 PEAR 与中间产物文件。

## 自测

```bash
python3 Target/0.Prepare/99_self_test.py
python3 Target/3.Analysis/99_self_test.py
python3 Target/4.Purify_UMI/99_self_test.py
```
