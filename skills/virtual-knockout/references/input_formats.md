# 输入格式

`vko_data.R load --input` 按扩展名判断格式，也可以给目录。

| 格式 | 怎么给 | 读取方式 |
|---|---|---|
| Seurat .rds | 文件路径 | 读 DefaultAssay 的 counts 层，可用 `--assay` 改。Seurat v5 拆分的 `counts.1`、`counts.2` 等层会自动合并。没有 counts 层时退回 data 层，并触发非 counts 警告。meta.data 全部保留 |
| SingleCellExperiment .rds | 文件路径 | 优先读 `counts` assay，colData 作为 meta |
| 稀疏矩阵 .rds | 文件路径 | 基因 x 细胞，或 `list(counts=, meta=)` |
| .h5ad | 文件路径 | 自动顺序：`raw/X`、`layers/counts`、`X`，可用 `--layer` 指定。基因名优先取 var 的 feature_name、gene_symbols 等列。obs 全部保留，支持 categorical 和 nullable 编码 |
| 10x 三件套 | 目录 | matrix.mtx(.gz)、features.tsv(.gz) 或 genes.tsv(.gz)、barcodes.tsv(.gz)。有第三列时只保留 Gene Expression |
| 10x .h5 / TISCH2 expression.h5 | 文件路径 | Cell Ranger v2/v3 结构 |
| counts 表 .csv/.tsv/.txt(.gz) | 文件路径 | 第一列为基因名，之后每列一个细胞。方向相反时加 `--transpose` |

## 基因名

- 行名大多为 Ensembl ID 时，先用文件自带的基因名列；没有时用 org.Hs.eg.db 转成基因名。
- 同名基因按行相加。
- 基因名看起来是小鼠格式（例如 Actb）时停止，当前版本只支持人类。
- 靶基因按完全匹配、忽略大小写、HGNC 别名的顺序解析。一个别名对应多个基因时会停下，请用户指定。

## 数值类型

读入后抽样检查非零值：

| 判断结果 | 条件 | 处理 |
|---|---|---|
| counts | 非负整数 | 正常运行 |
| log_normalized | 有小数，最大值小于 30 | 退出码 7，用户确认后先 expm1 还原再运行 |
| linear_normalized | 有小数，数值较大（TPM、CPM） | 退出码 7，用户确认后运行 |
| scaled_or_centered | 有负值 | 停止 |

## 外部注释表

`--meta` 接受 csv 或 tsv。程序会逐列尝试与细胞 ID 匹配：

1. 先试完全一致。
2. 不一致时，去掉 `-1` 后缀、`样本@`、`样本_` 前缀再试。

匹配率低于 90% 时停止。需要指定列时用 `--meta-cell-col`。注释表的列会加入 meta，与已有列重名时加 `.annot` 后缀。

## 公共数据

- **CELLxGENE**：下载 h5ad，自带统一的 cell_type、disease、tissue、donor_id。
- **TISCH2**：下载 `<ID>_expression.h5` 和 `<ID>_CellMetainfo_table.tsv`，注释列为 Celltype (major-lineage)、Celltype (minor-lineage)、Celltype (malignancy)。TISCH2 的表达矩阵可能已标准化，此时会触发非 counts 警告。
- **GEO**：自动识别 RAW.tar 中各 GSM 的 10x 文件、h5、counts 表，以及系列级的 h5ad、rds、mtx、counts 表。细胞名加 GSM 前缀，meta 中有 geo_sample 和 GSM 的 characteristics，可用于分组。补充文件里疑似注释表的文件会被单独提示。
