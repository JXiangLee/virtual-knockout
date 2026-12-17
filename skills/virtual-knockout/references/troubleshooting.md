# 排错

## R 版本

推荐 R 4.6 或更高。到 https://cloud.r-project.org 下载安装即可，旧版 R 不用卸载，装好后在 RStudio 的 Tools > Global Options > R version 中切换。

2026 年 11 月的 CRAN 情况：

- R 4.6 的 Windows、Apple 芯片 macOS 和 Intel macOS 都有 scTenifoldKnk 2.0.0 和 scTenifoldNet 1.4.3 的二进制包。
- R 4.5 的 Apple 芯片二进制包停在 scTenifoldKnk 1.1 和 scTenifoldNet 1.4，缺少种子参数和噪声阈值修正。这种情况下 `vko_run.R` 会以退出码 4 停止。

不能升级 R 时，可以从源码编译安装。Windows 需要先装 Rtools，macOS 需要 Xcode Command Line Tools 和 gfortran，然后运行：

```r
install.packages(c("scTenifoldNet", "scTenifoldKnk"), type = "source")
```

## R 包安装

- `check_env.R --install` 在中国时区默认使用清华镜像，也可以用 `--mirror cran` 改回官方源，或设置环境变量 `VKO_MIRROR`。
- 默认库没有写权限时，会改装到个人库 `R_LIBS_USER`。
- 设置 `VKO_NO_AUTO_INSTALL=1` 可以关闭运行时的自动安装。
- Bioconductor 包（fgsea、org.Hs.eg.db、AnnotationDbi）安装失败时，先单独运行 `BiocManager::install("fgsea")` 查看报错。
- `hdf5r` 在 Linux 上需要系统 HDF5 库（`libhdf5-dev`）。Windows 和 macOS 的二进制包已自带。

## 网络

- `check_env.R --net` 会测试 CELLxGENE、TISCH2、NCBI、Zenodo（MSigDB 基因集）。
- TISCH2 的网址是 `tisch.compbio.cn`。连不上时在浏览器打开 `https://tisch.compbio.cn/dataset/<ID>`，手动下载 `<ID>_expression.h5` 和 `<ID>_CellMetainfo_table.tsv`，再用 `--input` 和 `--meta` 读入。
- NCBI 偶尔返回 403，等几分钟重跑即可。已下载的文件会复用。
- 需要代理时，在终端设置 `HTTPS_PROXY` 后再运行。
- GO/KEGG 基因集第一次运行时从 Zenodo 下载，之后缓存在 `~/.virtual-knockout/cache/gene_sets.rds`。下载失败时，GO 会改用 org.Hs.eg.db 加 GO.db 的离线注释，KEGG 会跳过。

## 内存与时间

- 读入阶段的内存约为细胞数乘基因数的稀疏矩阵大小。超过 30 万个细胞的数据集在 16 GB 内存上可能读不进来，可以先在其他软件中按细胞类型取子集，再读入。
- 网络阶段的内存约为基因数的平方乘子网络数。2000 个基因约 1 到 2 GB。
- agent 单条命令有时间上限时，用 `vko_run.R --max-minutes 8` 分段运行。
- 运行被中断后，重跑同一命令会跳过已完成的种子。

## 常见报错

| 现象 | 处理 |
|---|---|
| 退出码 3 | 授权码缺失、被改动或已过期，联系卖家 |
| 退出码 7 | 需要用户确认，按输出说明转告用户 |
| 表达矩阵里没有靶基因 | 核对基因名；该数据集可能没测到这个基因，或已被作者过滤 |
| 注释表匹配率低 | 用 `--meta-cell-col` 指定细胞 ID 列；检查细胞名是否带样本前缀 |
| 子集 fail | 细胞太少或靶基因检出率太低，换细胞类型或数据集 |
| 噪声门槛拦下 | 靶基因在该网络中几乎没有出边，见 interpretation.md |
| 报告是英文 | 没有找到中文字体。macOS 自带苹方，Windows 自带微软雅黑；Linux 需安装 Noto Sans CJK |
| `h5ad 里没有 raw/X` | 用 `--layer X` 或 `--layer layers/counts` 指定 |
| 注释建议提示参考图谱下载失败 | SingleR 的 Human Primary Cell Atlas 参考数据首次使用时从 Bioconductor ExperimentHub 下载。下载失败时只用 MSigDB C8 给出谱系级建议；网络恢复后重跑 `vko_start.R --suggest` |
| UMAP 图没有生成 | 数据没有自带坐标且缺 uwot 或 irlba 包，运行 `check_env.R --install` 后重跑 `vko_analyze.R` |
