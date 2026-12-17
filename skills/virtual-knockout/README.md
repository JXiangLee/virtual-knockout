# 单细胞一键虚拟敲除（virtual-knockout）

把表达矩阵的路径告诉 AI 助手，再说出靶基因和配色，例如“用 /data/pd_snrna.rds 虚拟敲除 SNCA，配色用 npg”，它会调用本 skill 完成以下工作：

1. 读入你的表达矩阵。没有本地文件时也可以下载公共数据集。
2. 请你确认细胞类型和分组。
3. 用 scTenifoldKnk 在每个细胞类型的基因网络上敲除靶基因，并以 100 个表达匹配的随机基因敲除作参照做校准。
4. 输出下游基因表、GO/KEGG 富集、可视化图和 PDF 报告，结果放在表达矩阵旁边的 `VKO_<基因>_<日期>` 文件夹。

## 能做什么

| 项目 | 内容 |
|---|---|
| 输入 | Seurat .rds（含 v5 拆分层）、.h5ad、10x 三件套或 .h5、counts 的 csv/txt；或 GEO 的 GSE、TISCH2 数据集名、CELLxGENE 数据集 ID |
| 注释 | 沿用数据自带的细胞注释，或同文件夹里你自己的注释表；没有注释时自动聚类，用 SingleR + Human Primary Cell Atlas 给出建议标签，并用 MSigDB C8 基因集核对，由你选择是否采用 |
| 分组 | 同时含疾病和正常样本时，两组各自分析，再做描述性比较 |
| 校准 | 在同一网络上敲除靶基因和 100 个对照基因，逐基因判断扰动是否超过随机敲除；默认 1 个种子，与 scTenifoldKnk 默认一致 |
| 结果分档 | FDR < 0.05 为主结论，FDR < 0.2 和 p < 0.05 为探索档；每一档都与随机对照基因得到的基因数比较 |
| 可视化 | 特异性散点图、下游基因排名棒棒糖图、三档随机对照比较图、网络图、下游基因表达热图、GO/KEGG 富集点图、靶基因表达 UMAP 图；均为可在 Illustrator 中编辑文字的 PDF（图中英文），配色可自定义 |
| 输出 | 逐基因结果表、GSEA 与超几何检验、PDF 报告（默认中文） |

当前版本只支持人类数据。

## 系统要求

- R 4.6 或更高版本（[下载](https://cloud.r-project.org/)）。旧版本会给出提示，Apple 芯片 Mac 必须升级，原因见 `references/troubleshooting.md`。
- 内存 16 GB 或以上。
- 能访问 CRAN/Bioconductor（国内默认清华镜像），用公共数据时还需能访问 CELLxGENE、TISCH2、NCBI。
- 一个能运行终端命令的 AI agent，例如 Claude Code、OpenAI Codex、Google Antigravity、Gemini CLI、Cursor、GitHub Copilot、Trae、Qoder、CodeBuddy。没有 agent 也能直接用命令行，见文末。

## 安装

先装好 [R 4.6 或更高版本](https://cloud.r-project.org/)。R 包不用手动装，第一次运行时会自动安装，中国时区默认走清华镜像。

最省事的办法是直接对 AI 助手说“帮我安装 virtual-knockout skill”。想自己动手的话，任选一种：

**通用安装器**（需要 Node.js）

```bash
npx skills add JXiangLee/virtual-knockout        # 装到当前项目
npx skills add JXiangLee/virtual-knockout -g     # 装到全局，所有项目可用
```

**Claude Code**

```text
/plugin marketplace add JXiangLee/virtual-knockout
/plugin install virtual-knockout@virtual-knockout
```

**OpenAI Codex**，在 Codex 对话里输入

```text
$skill-installer install https://github.com/JXiangLee/virtual-knockout/tree/main/skills/virtual-knockout
```

**Gemini CLI**

```bash
gemini skills install https://github.com/JXiangLee/virtual-knockout.git --path skills/virtual-knockout
```

**手动安装**，适用于 Antigravity、Trae、Qoder、CodeBuddy 等：在仓库页面点 Code → Download ZIP，解压后运行

```bash
Rscript skills/virtual-knockout/scripts/install_skill.R --auto     # 自动装到本机已有的 agent
Rscript skills/virtual-knockout/scripts/install_skill.R --list     # 查看支持的 agent 和目录
```

装好后重启 agent。

## 激活授权码

本工具需购买授权后使用。第一次让 AI 跑分析时，它会停下来问你要授权码，把卖家发给你的授权码粘贴到对话框即可，AI 会自动保存。

也可以自己运行一次：

```bash
Rscript <skill 目录>/scripts/activate.R --key 你的授权码
Rscript <skill 目录>/scripts/activate.R --status      # 查看授权状态
```

授权码存在 `~/.virtual-knockout/license.key`，同一台电脑只需激活一次，换电脑时再激活一次。授权码带你的买家编号，每份报告都会写入这个编号。

依赖包可以让 AI 装，也可以自己运行 `Rscript <skill 目录>/scripts/check_env.R --install`，首次约 5 到 20 分钟。

## 使用示例

直接对 AI 说：

- 表达矩阵在 /data/lung_tumor.rds，虚拟敲除 PDCD1，配色用 npg
- 用 D:\scRNA\pbmc_counts.h5ad 敲除 IL7R，配色 #C0392B,#E67E22
- 没有本地数据时：帮我找帕金森病黑质的单细胞数据，虚拟敲除 TREM2

AI 会列出数据里的细胞类型请你选择；数据同时有疾病和正常样本、或者不是原始 counts 时也会先问你。确认后告诉你预计耗时，跑完后给出图和报告。

## 不用 AI，直接用命令行

```bash
S=virtual-knockout/scripts
# 第一步：读入并列出可选的注释、细胞类型和分组，结果目录建在矩阵旁边
Rscript $S/vko_start.R --input pd_seurat.rds --target SNCA --palette npg
# 第二步：按自己的选择一次跑完敲除、作图和报告
Rscript $S/vko_go.R --project VKO_SNCA_20261208 --annotation cell_type --celltypes "dopaminergic neuron" \
  --condition-col disease --disease-values "Parkinson disease" --normal-values normal
```

每个脚本加 `--help` 可查看全部参数。数据不是原始 counts 或某个子集细胞偏少时，`vko_go.R` 会停下说明原因，确认后加 `--accept-noncounts` 或 `--accept-warnings` 重跑。详细说明见 `references/workflow.md`，方法与验证见 `references/method.md`，结果怎么解读见 `references/interpretation.md`。

## 关于结果

虚拟敲除是对共表达网络的计算预测，不能替代实验。开发时的验证显示：

- 多种子平均时，对照校准让主结论的假阳性很少。默认的单种子运行更快，但换种子后具体基因可能变化。
- 在模拟数据上，逐基因检出真实下游基因的能力有限。
- 疾病组与正常组的比较只作描述，不给显著性结论。

没有检出特异基因时，报告会如实写明。

授权仅限购买者本人使用，条款见 `LICENSE.txt`。
