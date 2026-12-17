# virtual-knockout · 单细胞一键虚拟敲除

把单细胞表达矩阵的路径告诉 AI 助手，再说出靶基因和配色，例如“用 /data/pd_snrna.rds 虚拟敲除 SNCA，配色用 npg”，它就会调用这个 skill，用 scTenifoldKnk 在你选定的细胞类型里敲除这个基因，以 100 个表达匹配的随机基因敲除作参照做校准，输出下游基因表、GO/KEGG 富集、可视化图和 PDF 报告。

An Agent Skill for control-calibrated single-cell in silico gene knockout, built on scTenifoldKnk 2.0.0. Works in Claude Code, Codex, Gemini CLI, Antigravity, Cursor, GitHub Copilot and other agents that support `SKILL.md`. **A license key is required to run it.**

## 需要授权码

本工具需购买授权后使用。安装不需要授权码，第一次让 AI 跑分析时，它会停下来问你要授权码，把卖家发给你的授权码粘贴到对话框即可。获取方式：小红书/公众号 生信发文帮。

## 能做什么

| 项目 | 内容 |
|---|---|
| 输入 | Seurat `.rds`（含 v5 拆分层）、`.h5ad`、10x 三件套或 `.h5`、counts 的 csv/txt；没有本地文件时也可以用 GEO 的 GSE 编号、TISCH2 数据集名或 CELLxGENE 数据集 ID |
| 注释 | 沿用数据自带的细胞注释，或同文件夹里你自己的注释表；没有注释时自动聚类，用 SingleR 加 Human Primary Cell Atlas 给出建议标签，并用 MSigDB C8 基因集核对，由你决定是否采用 |
| 分组 | 同时含疾病和正常样本时两组各自分析，再做描述性比较 |
| 校准 | 在同一网络上敲除靶基因和 100 个表达匹配的对照基因，逐基因判断扰动是否超过随机敲除 |
| 结果分档 | FDR < 0.05 为主结论，FDR < 0.2 和 p < 0.05 为探索档，每一档都给出有多少随机对照基因达到同样的命中数 |
| 可视化 | 特异性散点图、下游基因排名棒棒糖图、三档随机对照比较图、网络图、下游基因表达热图、GO/KEGG 富集点图、靶基因表达 UMAP 图；都是可在 Illustrator 里编辑文字的 PDF，配色自定义 |
| 输出 | 逐基因结果表、GSEA 与超几何检验结果、PDF 报告，放在表达矩阵旁边的 `VKO_<基因>_<日期>` 文件夹 |

当前版本只支持人类数据。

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

**手动安装**，适用于 Antigravity、Trae、Qoder、CodeBuddy 等：点上方 Code → Download ZIP，解压后运行

```bash
Rscript skills/virtual-knockout/scripts/install_skill.R --auto     # 自动装到本机已有的 agent
Rscript skills/virtual-knockout/scripts/install_skill.R --list     # 查看支持的 agent 和目录
```

装好后重启 agent。

## 使用

直接对 AI 说：

- 表达矩阵在 /data/lung_tumor.rds，虚拟敲除 PDCD1，配色用 npg
- 用 D:\scRNA\pbmc_counts.h5ad 敲除 IL7R，配色 #C0392B,#E67E22
- 帮我找帕金森病黑质的单细胞数据，虚拟敲除 TREM2

AI 会列出数据里的细胞类型请你选择；数据同时有疾病和正常样本、或者不是原始 counts 时也会先问你。确认后告诉你预计耗时，跑完后给出图和报告。一个细胞类型约 6 分钟（2000 个基因、两核）。

## 方法和它的边界

结果是计算预测，不能替代实验验证。开发时的验证说明了这个方法能做到什么、做不到什么：

- **假阳性较少。** 真实数据上敲除一个基因后，把 100 个随机对照基因逐个当作靶基因重跑，靶基因的命中数没有超出随机水平时，报告会直接写明，不会硬给结论。
- **找真下游基因的能力有限。** 在 scTenifoldKnk 作者自带的 SERGIO 模拟数据上，真实同模块基因排名靠前，但主结论档的召回很低。没有检出特异基因时，不能据此说靶基因没有功能。
- **探索档要配合随机对照看。** FDR < 0.2 和 p < 0.05 两档里，随机基因敲除也常得到不少基因，报告会同时给出有多少对照达到同样的命中数。
- **单种子结果会变。** 默认 1 个种子，与 scTenifoldKnk 默认一致。换一个种子重跑，具体基因可能不同，需要更稳的排序时可以加种子数。
- **疾病组与正常组的比较只作描述**，不给显著性。把同一群细胞随机拆成两组测试时，这种比较照样会给出候选基因。

完整的验证数据和参数见 [method.md](skills/virtual-knockout/references/method.md)，结果怎么读见 [interpretation.md](skills/virtual-knockout/references/interpretation.md)，排错见 [troubleshooting.md](skills/virtual-knockout/references/troubleshooting.md)。

## 引用

本工具调用 scTenifoldKnk、scTenifoldNet、fgsea、msigdbr、Seurat、SingleR 等开源 R 包，数据可来自 CELLxGENE、TISCH2、NCBI GEO。发表时请按 [method.md](skills/virtual-knockout/references/method.md) 末尾的列表引用这些工具和数据库，以及所用数据集的原始论文。

## 许可

代码版权归作者所有，购买授权后可在自己的设备上使用，不得转售、分发或把授权码提供给他人，完整条款见 [LICENSE](LICENSE)。本工具调用的开源 R 包按各自的许可证使用。
