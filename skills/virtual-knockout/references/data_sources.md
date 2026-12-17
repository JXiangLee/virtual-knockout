# 数据来源与引用

| 来源 | 内容 | 访问方式 | 引用 |
|---|---|---|---|
| CELLxGENE Discover | 多组织、多疾病的人类单细胞数据，注释按统一本体标准化，h5ad 中含原始 counts | Curation API `api.cellxgene.cziscience.com/curation/v1/datasets`，h5ad 来自 `datasets.cellxgene.cziscience.com` | CZI Cell Science Program, et al. *Nucleic Acids Res* 53(D1):D886-D900 (2025)；并引用各数据集的原始研究 |
| TISCH2 | 肿瘤微环境单细胞数据，含恶性细胞和免疫细胞的统一注释 | `https://tisch.compbio.cn/static/data/<ID>/<ID>_expression.h5` 和 `_CellMetainfo_table.tsv` | Han Y, et al. *Nucleic Acids Res* 51(D1):D1425-D1431 (2023) |
| NCBI GEO | 作者上传的原始补充文件，格式不统一 | `ftp.ncbi.nlm.nih.gov/geo/series/` 与 E-utilities | 引用 GEO 编号对应的原始研究 |
| MSigDB | GO（C5）与 KEGG_LEGACY（C2）基因集 | msigdbr 包，从 Zenodo 下载 | Liberzon A, et al. *Cell Systems* 1(6):417-425 (2015)；GO 引用 Gene Ontology Consortium；KEGG 引用 Kanehisa M, et al. |

KEGG 数据有使用条款，商业用途需另行获得授权。本 skill 不随包分发 KEGG 基因集，由用户运行时自行下载。

方法引用：

- scTenifoldKnk：Osorio D, et al. *Patterns* 3(3):100434 (2022)。
- fgsea：Korotkevich G, et al. bioRxiv 060012 (2021)。
