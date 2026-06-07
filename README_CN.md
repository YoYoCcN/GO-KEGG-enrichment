# Networkgenes GO/KEGG 富集分析

本仓库提供一个带有详细中文注释的 R 脚本，用于对 `Networkgenes.txt` 中的人源候选基因进行 GO 和 KEGG 富集分析。

## 功能

该流程可以完成：

- 读取 `Networkgenes.txt` 候选基因；
- 清洗基因名；
- 将人类 Gene Symbol 转换为 ENTREZID；
- 进行 GO BP、GO CC、GO MF 富集分析；
- 进行 KEGG pathway 富集分析；
- 输出完整富集结果和显著富集结果；
- 输出 Symbol 到 ENTREZID 的映射表；
- 输出未成功映射的基因列表；
- 自动绘制 dotplot、barplot 和 GO 综合气泡图；
- 代码含手把手中文注释，适合新手学习和复现。

## 使用前准备

请准备候选基因文件：

```text
Networkgenes.txt
```

推荐格式为一行一个基因名，无表头：

```text
CXCR2
AKR1C1
PGR
GPRC5A
```

## 使用方法

1. 打开 RStudio；
2. 打开 `R/run_Networkgenes_GO_KEGG_enrichment_Chinese_annotated.R`；
3. 修改代码开头的 `PROJECT_DIR`，使其指向 `Networkgenes.txt` 所在文件夹；
4. 点击 `Source` 运行；
5. 在自动生成的 `Networkgenes_GO_KEGG_results` 文件夹中查看结果。

## 主要输出

包括：

- `Networkgenes_SYMBOL_to_ENTREZID_mapping.csv`
- `Networkgenes_unmapped_genes.csv`
- `GO_BP_enrichment_all_results.csv`
- `GO_CC_enrichment_all_results.csv`
- `GO_MF_enrichment_all_results.csv`
- `KEGG_enrichment_all_results.csv`
- `GO_KEGG_enrichment_all_results_combined.csv`
- `Networkgenes_GO_KEGG_summary.csv`
- GO/KEGG dotplot 和 barplot 的 PNG/PDF 图片

## 解释提醒

富集分析结果说明候选基因集合在某些功能或通路中存在统计聚集，但不能单独证明因果机制。建议结合差异表达、机器学习筛选、网络分析和实验验证综合解释。
