# 修改说明

本次更新以 RStudio 导出的 13 个 R 脚本为准，与仓库原有版本逐文件比对。图 2–5 的 4 个脚本有更新，图 7 和补图 S6 的 2 个脚本为新增。图 1、图 6 和补图 S1–S5 的 7 个脚本与导出版本一致。

## 更新的脚本

| 脚本 | 代码变更 |
| --- | --- |
| [Fig.2.R](HCM_scripts/Fig.2.R) | Fig. 2A 后半段的 WGCNA 模块与 GWAS 表型富集热图改用 Fisher 检验的原始 `pvalue < 0.05` 标注星号。热图颜色仍表示 `−log10(FDR)`，其中 FDR 通过 Benjamini–Hochberg 方法计算。 |
| [Fig.3.R](HCM_scripts/Fig.3.R) | Fig. 3B 的标记基因点图移除显式的 `scale.by = "size"`，改用 Seurat 的默认设置。Fig. 3D–E 改用心肌细胞的 AUCell 分数进行 limma 分析，AUC 排名截取到基因总数的 10%。更新 GO 生物过程基因集及热图行顺序，输出 HCM 与非衰竭对照的比较，以及女性和男性各自的 HCM 与对照比较。Fig. 3D 的上调和下调均按 BH 校正后 `P < 0.05` 标注。 |
| [Fig.4.R](HCM_scripts/Fig.4.R) | Fig. 4B 的点图也改用 Seurat 的默认 `scale.by`。Fig. 4D 改用活化成纤维细胞逐核计算的 AUCell 分数进行 limma 分析，比较女性与男性 HCM，AUC 排名截取到基因总数的 10%。上调和下调均按 BH 校正后 `P < 0.05` 标注，结果导出为 AUCell 差异分析 CSV 和条形图。 |
| [Fig.5.R](HCM_scripts/Fig.5.R) | Fig. 5B 的点图也改用 Seurat 的默认 `scale.by`。Fig. 5G 绘制候选基因表达时，使用 `cell_type` 字段选择巨噬细胞。 |

## 新增的脚本

| 脚本 | 分析内容 |
| --- | --- |
| [Fig.7.R](HCM_scripts/Fig.7.R) | 使用外部 GEO 数据集 [GSE174691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174691) 进行验证。脚本读入 9 个 10x 样本，后续质控前排除 GSM5322568，再筛选检测到 200–2,000 个基因且线粒体转录本比例低于 10% 的细胞核。按样本进行 Harmony 整合，注释细胞类型并对成纤维细胞亚群重新聚类。Fig. 7A–B 比较活化成纤维细胞和巨噬细胞的 AUCell 通路分数。Fig. 7C–D 对心肌细胞和成纤维细胞的候选基因绘制表达图，并对表达值大于零的细胞核进行性别间 Wilcoxon 检验。 |
| [Fig.S6.R](HCM_scripts/Fig.S6.R) | 读取 Fig. 7 生成的注释后 Seurat 对象，按性别计算 RNA 平均表达。Fig. S6A 绘制心肌细胞 ATP 代谢、细胞呼吸、脂肪酸 β 氧化和甘油三酯代谢的选定基因热图。Fig. S6B 绘制巨噬细胞候选基因的热图。 |

## 运行条件

- 脚本使用 `~/data`、`~/02_work_data/HCM_NF`、`~/04_data/GSE174691` 等本地输入路径，以及 `~/figure`、`~/03_figure` 等输出路径。运行前需准备相应数据和目录，并按环境调整路径。
- 导出包仅含 R 脚本。部分面板还依赖预处理后的 Seurat 对象、中间表格或通过 `source()` 加载的外部辅助脚本。Fig. S6 依赖 Fig. 7 生成的 `seurat_obj_15_3000_final.rds`。
- Fig. 3D–E 和 Fig. 4D 调用 limma 函数，运行这些代码段前需加载 `limma`。本次已核对脚本差异及文件内容，端到端分析尚未运行。
