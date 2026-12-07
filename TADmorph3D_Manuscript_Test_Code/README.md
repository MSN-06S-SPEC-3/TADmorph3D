# TADmorph3D manuscript reproduction code

对应最新版 TADmorph3D Software Article。解压后进入本目录运行下列命令。模拟矩阵由脚本按固定随机种子重新生成。主脚本和原始 .hic 文件需要单独准备。

## 脚本和图表

| 正文内容 | 脚本 | 主要输出 |
|---|---|---|
| Fig. 1 四类几何事件示意 | `schematic/draw_geometry.py` | `event-geometry.svg` |
| Fig. 2 与 Fig. S1，整体及四档噪声的 PR 曲线 | `insulation_vs_TADCompare/scan_PR_TADCompare_call_types.R` | `Fig_PR_type_sensitivity_pooled`、`Fig_PR_type_sensitivity_by_noise`，及完整调用的独立曲线 |
| Table 1 与候选范围分析 | `insulation_vs_TADCompare/diagnose_TADCompare_gap.R` 和 `build_table_1.R` | `Table_1.tsv`、未匹配坐标、`pre_tads` 漏检分类 |
| Fig. 3 与 Fig. S2，严格四分类恢复及坐标恢复 | `insulation_vs_TADCompare/benchmark_insulation_vs_TADCompare.R` | `Fig3_TADmorph3D_strict_event_recovery`、`Fig2_synthetic_boundary_detection_full_input_tol0bin`、`10_strict_event_recovery.tsv` |
| Fig. 4，HCT116 CTCF 耗竭案例 | `gse179542/run_GSE179542_real_validation.R` 和 `plot_GSE179542_aligned_scales.R` | 染色体汇总、坐标一致性、位点关联互作、`Fig_GSE179542_aligned_scales.pdf` |
| 基础回归测试 | `tests/test_pipeline_synthetic.R` | 检查几何匹配、互作归属和可选 cCRE 模块 |

`scan_PR_insulation_vs_TADCompare.R` 提供仅运行完整调用比较时使用的入口。正文 Fig. 2 和 Fig. S1 采用同时包含 Strength Change 排除分析的三条曲线。 `expected/` 保留稿件所用的对照结果表，其中包括 Fig. 2 的 PR 点、Table 1 的数据来源、严格事件恢复统计和真实数据的染色体摘要。TGIF 参考坐标与真值位于 `insulation_vs_TADCompare/TGIF_reference/`，来源和许可见同目录的 `PROVENANCE.txt`。

## 1. 模拟基准

准备 R、TADCompare、SpectralTAD、HiCcompare 和 ggplot2。正文 TGIF 分析记录的软件版本为 TADCompare 1.24.0、SpectralTAD 1.30.0、HiCcompare 1.36.0、ggplot2 4.0.4。版本变更可能改变结果。固定随机种子为 2026。

从 [TADssf3D 的论文快照](https://github.com/MSN-06S-SPEC-3/TADssf3D/tree/c4ea2c69826f788ddac467d0795f0afd654ecb8c/R) 单独下载原始 `pipeline.R` 文件。在 R 中可用 `tools::md5sum("D:/TADmorphconstruct/pipeline.R")` 检查。正文使用的 MD5 为 `a8d909fa621f6fb0b12be2a497055020`。请将示例路径改为该快照在本机的路径。

```powershell
Rscript run_manuscript_tests.R quick "D:/TADmorphconstruct/pipeline.R"
Rscript run_manuscript_tests.R simulation "D:/TADmorphconstruct/pipeline.R"
```

`quick` 只跑一组 TGIF 配对、一个噪声档和每种合成条件的一次重复，用于检查依赖和流程。 `simulation` 使用正文设置并将输出写到本目录的 `results/`。如在 RStudio 中分步运行，可将已校验的主脚本复制到 `insulation_vs_TADCompare/pipeline.r`，再运行下列代码。

```r
source("insulation_vs_TADCompare/benchmark_insulation_vs_TADCompare.R")
sim <- run_insulation_tadcompare(root = getwd())

source("insulation_vs_TADCompare/scan_PR_TADCompare_call_types.R")
pr <- run_tadcompare_type_audit(root = getwd())

source("insulation_vs_TADCompare/diagnose_TADCompare_gap.R")
gap <- run_tadcompare_gap_diagnostic(root = getwd())

source("insulation_vs_TADCompare/build_table_1.R")
build_table_1(gap, pr, file.path(gap, "Table_1.tsv"))
```

如只需从正文数据重建 Table 1，可使用下列命令。

```r
source("insulation_vs_TADCompare/build_table_1.R")
build_table_1("expected/tgif_candidates", "expected/tgif_pr", "Table_1.tsv")
```

## 2. Figure 4 真实数据

安装支持 `boundary_evidence` 参数的 TADmorph3D 包及其依赖，以及 strawr 和 TADCompare。准备 [GSE179542](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179542) 的两个合并矩阵，并保持原文件名。

- `GSE179542_Con_HiC.combined.hic`
- `GSE179542_IAA_HiC.combined.hic`

```powershell
Rscript run_manuscript_tests.R gse179542 "D:/GSE"
```

分析固定为 chr8、50 kb、control → depletion，输出写入数据目录下的 `results/`。正文图使用事件 `8_EV00015`、边界 `109900000` bp。分开运行时，可将 `run_GSE179542_validation()` 的返回路径作为绘图函数的 `run_dir`，或直接使用已有的完整结果目录。

```r
source("gse179542/run_GSE179542_real_validation.R")
source("gse179542/plot_GSE179542_aligned_scales.R")
run_dir <- run_GSE179542_validation("D:/GSE")
plot_GSE179542_aligned_scales(
  "D:/GSE", run_dir = run_dir, event_id = "8_EV00015", boundary_bp = 109900000
)
```

## 3. 基础检查与示意图

```powershell
Rscript tests/test_pipeline_synthetic.R "D:/TADmorphconstruct/pipeline.R"
python schematic/draw_geometry.py
```

基础检查中的 cCRE 分支需要 IRanges 和 S4Vectors。Figure 1 脚本仅使用 Python 标准库。
