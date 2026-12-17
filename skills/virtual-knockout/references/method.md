# 方法、验证与局限

## 引擎

每个子集（一个细胞类型，有分组时再分疾病组和正常组）单独建网络。基因面板先去掉核糖体和线粒体基因，再按分箱离散度取最多 2000 个高变基因，并强制加入靶基因。

默认只用 1 个种子，种子号为 1，与 `scTenifoldKnk()` 的默认设置一致。`--n-seeds` 可以加种子数。每个种子的计算步骤与 scTenifoldKnk 2.0.0 单基因敲除一致：

1. `cpmNormalization`。
2. `makeNetworks`，参数为 nNet 10、nCells 500、nComp 3、q 0.9。
3. `tensorDecomposition`，K 为 3。
4. `strictDirection`，lambda 为 0，然后去掉自环并转置。
5. 敲除：把被敲除基因所在行（出边）置零。
6. `manifoldAlignment`，d 为 2。
7. `dRegulation`。

开发时把同一份数据分别交给 `scTenifoldKnk()` 和本引擎，WT 网络、距离、Z 和 p.adj 的最大差值都是 0。

本引擎与直接调用 `scTenifoldKnk()` 只有一处不同。WT 网络只建一次，靶基因和 100 个对照基因都在这同一个网络上敲除。这样，靶基因和对照之间的差别只来自被敲除的基因本身，不混入网络构建时的抽样差异。网络固定后，2000 个基因的一次敲除加比对在两核机器上约 4 秒，主要耗时在建网络。

对照基因的选法：在面板基因里按检出率和平均表达（log1p CPM）的秩距离，找出与靶基因最接近的 200 个，再从中随机抽 100 个。

## 为什么要对照校准

对 BMP1 胶质瘤项目的复核发现了三个问题：

- scTenifoldKnk 的标准检验在任何敲除中都会把网络枢纽基因排在前面。
- 10 个对照全部给出相同的枢纽基因。
- 在同一网络上追加 150 个对照后，随机基因给出的下游基因数可以超过 BMP1，基因列表也高度重合。

另外，1.0.3 版的统计量在 WT 对 WT 的空比对里会报出 23 到 32 个显著基因，修正版报 0 个。逐基因的扰动距离与基因入边权重的 Spearman 相关约 0.82 到 0.86。scTenifoldKnk README 自己也写明，多数敲除共有的扰动属于背景反应。

## 特异性统计

1. 每个种子内，对每个基因 g，取 100 个对照敲除给出的 dRegulation Z 值，算中位数和 MAD。
2. 靶基因的稳健标准分为（Z_靶(g) − 中位数）/ MAD。MAD 的下限为全体基因 MAD 中位数的 10%。
3. 得到特异性分数 S(g)。多种子时先在种子间取平均。
4. 构造零分布：每个对照依次充当伪靶基因，对其余 99 个对照算同样的 S。对照自己也有真实的网络邻居，会落在分布的右尾，所以只用分布主体估计中心和尺度，即 Efron 经验零分布的思路，用中位数和 MAD 估计。
5. 按网络中心性百分位分 4 层（0–50、50–80、80–95、95–100）分别估计零分布。
6. 单侧 p 取自正态分布，再做 BH 校正。
7. 结果分三档。FDR < 0.05 为主结论档，基因称为特异下游基因。FDR < 0.2 和原始 p < 0.05 为两个探索档。每个基因归入它达到的最严一档，结果表的 `tier` 列写明档位。三个阈值分别由 `--fdr`、`--fdr-explore`、`--p-explore` 设定。
8. 运行层面：每一档都把每个对照当作伪靶基因，在同一阈值下统计通过的基因数，与靶基因的数目比较，得到经验 p 和“不少于靶基因的对照个数”。这里的计数按阈值累计，不按档互斥。

探索档必须和运行层面一起看。随机基因敲除在宽阈值下也常得到不少基因，见下面的验证表。经验 p 不低于 0.05 时，这一档的命中数与随机基因相当。

**噪声门槛**：dRegulation 把距离不超过 sqrt(eps)·max|坐标| 的基因视为没有移动。靶基因敲除后，若多数种子中有 50% 以上的基因处于这个水平，说明靶基因在网络里几乎没有出边。这时 Z 只是被标准化的噪声，程序不报告逐基因结果和富集，并在报告中写明。

**富集**：以 S 为排序统计量做 fgsea，不受分档影响。超几何检验按档累计取基因，依次为主结论档、主结论加 FDR 探索档、三档合计，基因数不少于 5 个且比上一档多时才做，文件名标明 `main`、`explore_fdr`、`explore_p`，背景为全部面板基因。基因集来自 MSigDB：GO BP、CC、MF 和 KEGG_LEGACY。

**疾病组与正常组比较**：对每个敲除基因计算两组 Z 值之差，用同样的对照校准得到组间差异的 z。单种子时 |z| 大于 3 的基因列为候选；多种子时还要求所有种子方向一致。这一部分只作描述，原因见下节。

## 注释建议与可视化

数据没有细胞类型注释时，`vko_annotate.R suggest` 按 Seurat 标准流程聚类，每个聚类用 SingleR 以 Human Primary Cell Atlas 的 label.main 为参考注释，同时用 MSigDB C8 细胞类型基因集按聚类平均表达打分。两条依据在粗粒度谱系上是否一致记为 agreement，一致且来自 SingleR 的标为高可信度。参考图谱中没有的细胞类型（例如成牙本质细胞）常被标为相近的干细胞或基质细胞，并显示为低可信度，需要用户结合组织来源判断。

表达热图和 UMAP 图用每个细胞按文库大小标准化到 1e4 后取 log1p 的表达值。非 counts 输入先还原到线性尺度。热图对每个基因在各细胞类型间做 z 分数。UMAP 坐标优先使用数据自带的降维结果，其次用注释步骤算出的坐标，都没有时在最多 2 万个细胞上用 2000 个高变基因、30 个主成分和 uwot 现算。

## 开发时的验证结果

SERGIO 的真值按同一模块的基因计算，100 个基因各作一次靶基因，其余 99 个作对照。表中“命中中真阳性比例”指命中基因里同模块基因的占比，随机猜为 0.27。

| 测试 | 设置 | 结果 |
|---|---|---|
| 与原函数等价 | 500 基因、1500 细胞 | WT、距离、Z、p.adj 差值为 0 |
| 真实数据 GSE131928 恶性细胞，单种子 | BMP1，1995 个网络基因，100 个对照，种子 101 和 102 各算一次 | 两档 FDR 都是 0 个基因。p < 0.05 两次各 13 个，两次的基因没有重合，100 个对照中有 41 和 38 个不少于 BMP1。两次特异性分数的 Spearman 相关为 0.51。对照当伪靶基因时 FDR < 0.05 最多 21 和 28 个 |
| 同上，2 个种子平均 | 同上 | FDR < 0.05 为 0 个，对照全部为 0 个。FDR < 0.2 为 0 个，对照最多 311 个。p < 0.05 为 5 个，46 个对照不少于 BMP1 |
| 同上，标准检验 | 未校准 | BMP1 为 43 和 46 个，对照中位数约 46 |
| 同上，scTenifoldKnk 2.0.0 自带 `empiricalNull` | 单次敲除内估计零分布，不用对照 | FDR < 0.05 时 BMP1 为 0 个。p < 0.05 时 BMP1 为 140 和 125 个，对照中位数 75 和 87，有 14 和 22 个对照不少于 BMP1 |
| SERGIO，单种子 | 种子 1、2、3 各算一次 | 命中中真阳性比例，FDR < 0.05 为 0.50、0.19、0.05，FDR < 0.2 为 0.47、0.71、0.04，p < 0.05 为 0.55、0.71、0.43。FDR < 0.05 的误报为 20、35、18 个 |
| SERGIO，3 个种子平均 | 同上 | FDR < 0.05 真阳性 0 个，误报 10 个，全部来自 1 个靶基因。FDR < 0.2 为 419 对真阳性、139 对误报，比例 0.75。p < 0.05 为 558 对、276 对，比例 0.67 |
| SERGIO，原版标准检验 | 种子 1，p < 0.05 | 351 对真阳性、403 对误报，比例 0.47 |
| SERGIO，按模块的排序 AUC | 3 个种子平均 | C1 到 C5 依次为 0.73、0.88、0.97、0.32、0.94。C4 有 40 个基因，99 个对照中 39 个与靶基因同模块，同模块扰动被对照吸收，排序反而靠后 |
| SERGIO，共表达参照 | 只按靶基因与其他基因的 Spearman 相关排序，不在流程内 | 同模块 AUC 为 0.96，网络敲除为 0.68。这个基准把同模块当真值，天然偏向共表达，说明它测不出网络敲除比共表达多出的信息 |
| 合成调控子 | 600 基因中一个调控子驱动 30 个靶基因 | nComp 为 3 时网络没有捕获调控边；nComp 为 10 时捕获了调控边，但扰动距离在随机敲除下同样偏向这个模块，特异基因 0 到 1 个 |
| 无关基因 | 与所有基因独立 | 93% 到 98% 的基因处于噪声水平，被噪声门槛拦下 |
| 随机拆分同一群细胞作两组 | 2 个种子 | 组间比较给出 13 个候选，所以比较只作描述 |
| 按性别拆分同一批恶性细胞作两组 | 单种子，500 基因，30 个对照 | 两个细胞类型分别给出 14 和 8 个候选 |

结论：多种子平均时，对照校准让主结论档的误报很少；单种子时换一个种子结果就明显不同，主结论档的误报也增多，具体基因要换种子重复后再下结论。探索档在模拟数据上对同模块基因有富集，但在真实数据上，BMP1 在 p < 0.05 档的命中数与随机基因相当。扰动距离主要反映网络结构和敲除强度，逐基因检出能力弱。没有检出特异基因时，不能推断靶基因没有功能。

开发初稿里写的“SERGIO 误报为 0”只基于 15 个靶基因，扩展到全部 100 个靶基因后不成立，以本表为准。

## 参数

| 参数 | 默认 | 说明 |
|---|---|---|
| `--n-seeds` | 1 | 与 scTenifoldKnk 默认一致。种子越多，特异性分数越稳，耗时按种子数成倍增加 |
| `--n-controls` | 100 | 至少 20。对照越多，零分布越细 |
| `--n-genes` | 2000 | 时间和内存随基因数平方增长，16 GB 内存建议不超过 3000 |
| `--nnet` / `--ncells` / `--ncomp` | 10 / 500 / 3 | scTenifoldKnk 默认值。改大 nComp 能捕获更小的共表达模块，见上表的合成测试，属于高级选项 |
| `--min-cells` | 200 | 低于此值不运行；低于 500 会给出警告 |
| `--min-detection` | 0.01 | 靶基因检出率低于此值不运行；低于 5% 会给出警告 |
| `--fdr` | 0.05 | 主结论档的 FDR 阈值，`vko_analyze.R` 的参数 |
| `--fdr-explore` | 0.2 | FDR 探索档阈值，`vko_analyze.R` 的参数 |
| `--p-explore` | 0.05 | 原始 p 探索档阈值，`vko_analyze.R` 的参数 |

运行时间：两核测试机上，2000 个基因、每个子网络 500 个细胞时，单个子网络约 5 秒，10 个子网络连同张量分解约 50 秒，101 次敲除约 5 分钟。也就是每个子集每个种子约 6 分钟，默认 1 个种子时每个子集约 6 分钟。Apple 芯片 Mac 通常更快。

## 引用

发表时请引用下列工具和数据库，以及所用数据集的原始论文。R 包的准确引用格式可在 R 里运行 `citation("包名")` 得到。

方法与统计

- Osorio D, et al. scTenifoldKnk: an efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. *Patterns* 3(3):100434 (2022).
- Osorio D, et al. scTenifoldNet: a machine learning workflow for constructing and comparing transcriptome-wide gene regulatory networks from single-cell data. *Patterns* 1(9):100139 (2020).
- Efron B. Large-scale simultaneous hypothesis testing: the choice of a null hypothesis. *JASA* 99:96-104 (2004).
- Korotkevich G, et al. Fast gene set enrichment analysis. bioRxiv 060012 (2021). fgsea 包。

细胞注释与降维（数据没有自带注释或坐标时才用到）

- Aran D, et al. Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. *Nat Immunol* 20:163-172 (2019). SingleR 包。
- Mabbott NA, et al. An expression atlas of human primary cells: inference of gene function from coexpression networks. *BMC Genomics* 14:632 (2013). Human Primary Cell Atlas 参考图谱，经 celldex 包获取。
- Seurat：聚类和标志基因用，引用格式运行 `citation("Seurat")`。
- uwot 与 UMAP：现算二维坐标时用，引用格式运行 `citation("uwot")`。

基因集

- Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. *Cell Syst* 1(6):417-425 (2015). GO、KEGG 和 C8 基因集经 msigdbr 包从 MSigDB 获取，KEGG 基因集的使用另受 KEGG 条款约束。

数据库（用到哪个引用哪个）

- Han Y, et al. TISCH2: expanded datasets and new tools for single-cell transcriptome analyses of the tumor microenvironment. *Nucleic Acids Res* 51(D1):D1425-D1431 (2023).
- CZ CELLxGENE Discover，引用格式见 https://cellxgene.cziscience.com 的 Cite us 页面。
- NCBI Gene Expression Omnibus，以及所下载 GSE 的原始论文。
