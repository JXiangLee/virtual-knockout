# 脚本、参数与输出

所有脚本都支持 `--help`，也都接受 `--license <授权码>` 临时指定授权码。

## activate.R / check_env.R / install_skill.R

| 命令 | 作用 |
|---|---|
| `activate.R --key K` / `--status` / `--remove` | 保存、查看、删除授权码。授权码存放在 `~/.virtual-knockout/license.key` |
| `check_env.R [--install] [--mirror cn\|cran] [--net]` | 检查 R 版本、内存、依赖包、中文字体和网络 |
| `install_skill.R --auto \| --agent codex,trae \| --list` | 把 skill 复制到各 agent 的 skills 目录 |

## vko_start.R / vko_go.R（一键流程）

| 命令 | 主要参数 | 作用与输出 |
|---|---|---|
| `vko_start.R` | `--input --target [--palette --disease --project --assay --layer --transpose --suggest --no-suggest --resolution 0.8 --accept-noncounts]` | 调用 load 和 inspect，读入同文件夹里能按细胞名对上的注释表，数据没有细胞类型注释时调用 `vko_annotate.R suggest`。输出 `annotation/options.tsv`（各注释方案下的细胞类型、细胞数、检出率、状态）和 `annotation/group_options.tsv`，正常结束时以退出码 7 停下等用户选择 |
| `vko_go.R` | `--project --annotation 列名\|ALL --celltypes "a;b" [--condition-col --disease-values --normal-values --palette --report-lang --max-minutes --ncores --n-seeds 1 --n-genes 2000 --n-controls 100 --accept-noncounts --accept-warnings]` | 依次调用 plan、run、analyze。数据不是 counts 且未确认时、运行前检查有 warn 且未确认时，以退出码 7 停下。参数与上次相同时沿用 plan.json，已完成的种子跳过 |

状态的含义：细胞少于 200 或靶基因检出率低于 1% 为“不能运行”；细胞少于 500 或检出率低于 5% 为“可运行但有提示”。

## vko_data.R

| 子命令 | 主要参数 | 输出 |
|---|---|---|
| `search` | `--source cellxgene\|tisch2\|geo --terms "a;b" [--tissue] [--max-cells 300000] [--outdir]` | `candidates_<source>.csv` |
| `load` | `--input --target [--palette]`，或 `--source --dataset --target`。可选 `--project --disease --meta --meta-cell-col --layer --assay --transpose --files --confirm-download --accept-noncounts`。不给 `--project` 时目录建在矩阵所在文件夹下，名为 `VKO_<基因>_<日期>` | `input/expression.rds`、`input/meta.tsv`、数据自带坐标时另有 `input/embedding.tsv`、`vko_state.json`（含配色）、`download/` |
| `inspect` | `--project` | `input/meta_columns.tsv`、`input/meta_values.tsv` |
| `accept-noncounts` | `--project` | 在状态文件里记录用户已同意 |

## vko_annotate.R

| 子命令 | 参数 | 输出 |
|---|---|---|
| `suggest` | `--resolution 0.8 --dims 20 --max-cells 60000` | `annotation/annotation_suggestions.csv`、`cluster_labels_template.csv`、`umap_suggested_labels.pdf`，并在 meta 中写入 `vko_cluster` 列 |
| `apply` | `--map cluster_labels.csv` | 在 meta 中写入 `vko_celltype` 列 |

## vko_plan.R

```text
--celltype-col  --celltypes "A;B"
[--condition-col --disease-values "x;y" --normal-values "z"]
[--n-controls 100 --n-seeds 1 --n-genes 2000 --nnet 10 --ncells 500 --ncomp 3
 --min-cells 200 --min-detection 0.01 --seed-base 1]
```

输出：

- `input/subsets/<子集>.rds`
- `input/subsets/<细胞类型>_controls.tsv`
- `input/subset_checks.tsv`
- `plan.json`

子集名为 `<细胞类型>__all`，有分组时为 `__disease` 和 `__normal`。同一细胞类型的疾病组和正常组共用基因面板和对照基因。

## vko_run.R

```text
--project [--subset NAME] [--ncores N] [--max-minutes M]
```

每个种子输出：

- `runs/<子集>/seed<k>.rds`：内含 Z、距离、p.adj 和噪声阈值矩阵，以及中心性和靶基因出边。
- `runs/<子集>/WT_seed<k>.rds`。

每个子集另有 `direction.rds`。已存在的种子结果与当前计划一致时会跳过；重新 plan 改了基因数、对照或网络参数后，旧结果会被重新计算。

## vko_analyze.R

```text
--project [--fdr 0.05] [--fdr-explore 0.2] [--p-explore 0.05] [--palette 名称|颜色] [--report-lang zh|en] [--no-enrich] [--no-report]
```

不给 `--palette` 时用 load 时记下的配色，都没有时用默认配色。

| 文件 | 内容 |
|---|---|
| `results/<子集>_downstream_genes.csv` | rank、gene、specificity_score、z、p、FDR、tier、hub_percentile、edge_from_target、predicted_direction、std_scTenifoldKnk_*、controls_median_Z。多种子时另有 n_seeds_score_gt2 和 spec_seed* |
| `results/<子集>_control_knockouts.csv` | 每个对照当作伪靶基因时各档的基因数，列为 n_main、n_explore_fdr、n_explore_p |
| `results/<子集>_standard_test_counts.csv` | 未校准标准检验下，每个敲除在每个种子的显著基因数 |
| `results/<子集>_GSEA_<GO_BP\|GO_CC\|GO_MF\|KEGG>.csv` | GSEA 结果 |
| `results/<子集>_ORA_<main\|explore_fdr\|explore_p>_<集合>.csv` | 超几何检验，按档累计取基因，不少于 5 个时才有 |
| `results/<细胞类型>_disease_vs_normal.csv` | 组间描述性比较 |
| `results/<子集>_expression_heatmap.csv` | 排名前 30 的基因在各细胞类型中的平均表达（log1p 标准化值），热图的数据 |
| `results/target_umap_data.tsv` | UMAP 图的坐标、细胞类型和靶基因表达，最多 3 万个细胞 |
| `input/embedding_computed.tsv` | 数据没有自带坐标时现算的 UMAP，重跑时直接复用 |
| `results/summary.json` | 汇总数字，agent 汇报用 |
| `figures/<子集>_*.pdf` | specificity、lollipop（前 30 个基因排名）、runlevel（三档各一幅小图）、standard、network、heatmap（各细胞类型表达）、GSEA_* 各图，多种子时另有 seeds，文字可编辑 |
| `figures/target_umap.pdf` | 靶基因表达 UMAP 图，左为被分析的细胞类型，右为靶基因表达 |
| `VKO_report_<基因>_<日期>.pdf` | 报告 |

## 常见场景

- **只想先看能不能跑**：`vko_plan.R --n-controls 30 --n-genes 1000` 做一次快速试跑，正式分析再用默认值重新 plan。
- **想要更稳定的基因排序**：`vko_plan.R --n-seeds 3` 或更多，耗时按种子数成倍增加。其他参数不变时，已跑完的种子会保留，只补跑新增的种子。
- **多个细胞类型**：`--celltypes "CD8+ T cell;NK cell"` 会各自成为子集，可用 `vko_run.R --subset` 分开运行。
- **换配色重出图**：只需重跑 `vko_analyze.R --palette ...`，不必重跑敲除。
- **换分档阈值**：同上，重跑 `vko_analyze.R --fdr 0.05 --fdr-explore 0.2 --p-explore 0.05` 并改成需要的值。
