# ==================================================================================================
# 【新手中文详细注释版说明】
# 这个文件是在原始 GO/KEGG 富集分析 R 脚本基础上增加中文说明后的版本。
# 原始代码行没有改动；新增内容均为以 # 开头的中文注释，不影响 R 运行。
#
# 【这个脚本主要做什么】
# 1. 读取 Networkgenes.txt 中的候选基因列表。
# 2. 将人类基因 Symbol 转换为 ENTREZID。
# 3. 分别进行 GO Biological Process、GO Cellular Component、GO Molecular Function 富集分析。
# 4. 进行 KEGG pathway 富集分析。
# 5. 输出完整富集结果、显著富集结果、基因 ID 映射表、未成功映射基因表和汇总表。
# 6. 自动绘制 GO/KEGG dotplot、barplot 和 GO 三大类综合 dotplot。
#
# 【运行前必须准备】
# 1. 安装 R 和 RStudio。
# 2. 安装 Bioconductor 相关包，尤其是 clusterProfiler、org.Hs.eg.db、AnnotationDbi。
# 3. 准备候选基因文件 Networkgenes.txt。
# 4. 确保 PROJECT_DIR 指向 Networkgenes.txt 所在文件夹。
#
# 【Networkgenes.txt 文件格式】
# 文件中可以是一列基因名，也可以用空格、逗号、分号、Tab 分隔。
# 推荐一行一个基因名，例如：
# CXCR2
# AKR1C1
# PGR
# GPRC5A
#
# 【输出结果在哪里】
# 所有结果会保存到 OUTPUT_DIR 指定的文件夹：Networkgenes_GO_KEGG_results。
#
# 【结果解释提醒】
# 1. p.adjust < 0.05 通常表示 BH 校正后显著富集。
# 2. GeneRatio 表示你的输入基因中命中该功能条目的比例。
# 3. Count 表示命中该功能条目的输入基因数量。
# 4. 富集分析只能说明候选基因集合在某些功能或通路中聚集，不能单独证明因果机制。
# 5. KEGG 结果依赖 KEGG 数据库当前注释和网络访问环境，若失败可稍后重试或检查 clusterProfiler 版本。
# ==================================================================================================

############################################################
# 【脚本标题】
# 本脚本用于对 Networkgenes.txt 中的人源候选基因进行 GO 和 KEGG 富集分析。
# GO and KEGG enrichment analysis for Networkgenes.txt
############################################################

# 【用户需要重点修改】项目文件夹路径。
# 这里必须改成你自己电脑上 Networkgenes.txt 所在的文件夹路径。
# 注意：Windows 路径可以使用正斜杠 /，例如 F:/WorkBase/PAH Machine Learing。
PROJECT_DIR <- "F:/WorkBase/PAH Machine Learing"
# 【输入文件】候选基因文件路径。
# 默认读取 PROJECT_DIR 文件夹下的 Networkgenes.txt。
GENE_FILE <- file.path(PROJECT_DIR, "Networkgenes.txt")
# 【输出文件夹】所有 CSV 表格和图片都会保存到这个文件夹。
# 如果文件夹不存在，后面代码会自动创建。
OUTPUT_DIR <- file.path(PROJECT_DIR, "Networkgenes_GO_KEGG_results")

# 【显著性阈值】BH 校正后的 P 值阈值。
# p.adjust < 0.05 的条目会被另外保存为 significant 结果表。
P_ADJUST_CUTOFF <- 0.05
# 【q value 阈值】这里定义了 q value cutoff。
# 注意：当前 enrichGO/enrichKEGG 中实际设置 qvalueCutoff = 1，因此这里主要作为保留参数。
QVALUE_CUTOFF <- 0.20
# 【绘图显示数量】每类富集图默认最多展示前 20 个条目。
# 如果结果太多但图太拥挤，可以改小；如果想展示更多，可以改大。
SHOW_N <- 20

# 【所需 R 包】这里列出脚本运行必须安装的 R 包。
# clusterProfiler、org.Hs.eg.db、AnnotationDbi 属于 Bioconductor 常用注释/富集分析包。
required_pkgs <- c(
  "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi",
  "ggplot2", "dplyr", "stringr", "readr", "forcats", "tidyr"
)

# 【检查缺失包】检查 required_pkgs 中哪些包尚未安装。
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

# 【缺包处理】如果有包缺失，脚本会停止并提示你先安装。
# 这个脚本不会自动安装包，目的是避免因安装失败导致后续错误不清楚。
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required R package(s): ",
    paste(missing_pkgs, collapse = ", "),
    "\nPlease install them before running this script."
  )
}

# 【加载包】加载所有需要的 R 包，并隐藏启动提示信息，让控制台更干净。
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(readr)
  library(forcats)
  library(tidyr)
})

# 【创建输出文件夹】如果结果文件夹不存在，就自动创建。
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Palette matched to the user's previous boxplot style.
# 【配色设置】下面几行定义图形颜色。
# 当前配色为浅蓝、浅粉和红色，和你之前的箱线图风格保持一致。
color_control <- "#A9D1E8"
color_mid <- "#F6C1C3"
color_disease <- "#E68589"
color_text <- "#222222"

# 【函数说明】定义统一的 ggplot 图形主题。
# 作用是让 dotplot、barplot 的字体、边框、网格、图例风格保持一致。
theme_enrich <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.35),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.7),
      axis.text = element_text(color = color_text),
      axis.title = element_text(color = color_text, face = "bold"),
      plot.title = element_text(color = color_text, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(color = color_text, hjust = 0.5),
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey96", color = "grey55"),
      strip.text = element_text(face = "bold", color = color_text)
    )
}

# 【函数说明】同时保存 PNG 和 PDF 两种格式的图片。
# PNG 适合快速查看和投稿系统上传；PDF 适合后期矢量编辑。
save_plot_pair <- function(plot_obj, filename, width = 8, height = 6) {
  ggsave(
    filename = file.path(OUTPUT_DIR, paste0(filename, ".png")),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )
  ggsave(
    filename = file.path(OUTPUT_DIR, paste0(filename, ".pdf")),
    plot = plot_obj,
    width = width,
    height = height,
    bg = "white"
  )
}

# 【函数说明】清洗输入基因列表。
# 它可以处理逗号、分号、Tab、空格等不同分隔格式，并统一转成大写。
clean_gene_vector <- function(x) {
  x <- x[!is.na(x)]
  x <- unlist(strsplit(x, "[,;\\t ]+"))
  x <- trimws(x)
  x <- x[x != ""]
  unique(toupper(x))
}

# 【读取基因文件】按行读取 Networkgenes.txt。
# 如果文件路径不对，通常会在这里报错。
gene_lines <- readLines(GENE_FILE, warn = FALSE, encoding = "UTF-8")
# 【清洗基因名】去除空格、空行，并统一转换为大写基因 Symbol。
gene_symbols <- clean_gene_vector(gene_lines)

# 【输入基因数量检查】富集分析通常需要至少几个基因。
# 如果清洗后少于 3 个基因，脚本会停止。
if (length(gene_symbols) < 3) {
  stop("Too few genes were found in: ", GENE_FILE)
}

# 【基因 ID 转换】把基因 Symbol 转换为 ENTREZID。
# clusterProfiler 的 GO/KEGG 富集通常需要 ENTREZID 作为输入。
gene_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = gene_symbols,
  keytype = "SYMBOL",
  columns = c("SYMBOL", "ENTREZID", "GENENAME")
) %>%
  as_tibble() %>%
  filter(!is.na(ENTREZID), ENTREZID != "") %>%
  distinct(SYMBOL, ENTREZID, .keep_all = TRUE)

# 【未映射基因】找出没有成功转换成 ENTREZID 的基因。
# 这些基因会输出到 unmapped_genes 文件中，方便检查是否是别名或拼写问题。
unmapped_genes <- setdiff(gene_symbols, gene_map$SYMBOL)

# 【输出文件】保存 Symbol 到 ENTREZID 的映射结果。
# 这个表可用于检查哪些输入基因成功参与富集分析。
write.csv(
  gene_map,
  file.path(OUTPUT_DIR, "Networkgenes_SYMBOL_to_ENTREZID_mapping.csv"),
  row.names = FALSE
)

# 【输出文件】保存未能映射到 ENTREZID 的基因。
# 未映射原因可能包括基因别名、旧名称、非人源基因、拼写错误等。
write.csv(
  data.frame(UnmappedGene = unmapped_genes),
  file.path(OUTPUT_DIR, "Networkgenes_unmapped_genes.csv"),
  row.names = FALSE
)

# 【最终用于富集分析的基因 ID】去重后的 ENTREZID 列表。
entrez_ids <- unique(gene_map$ENTREZID)

# 【映射后数量检查】如果成功映射的 ENTREZID 少于 3 个，富集分析意义很有限，因此停止。
if (length(entrez_ids) < 3) {
  stop("Too few genes were mapped to ENTREZID for enrichment analysis.")
}

# 【函数说明】运行 GO 富集分析。
# ontology 参数可以是 BP、CC 或 MF。
run_go <- function(ontology) {
  clusterProfiler::enrichGO(
    gene = entrez_ids,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = ontology,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    readable = TRUE
  )
}

# 【GO BP 富集】Biological Process，主要解释候选基因参与哪些生物过程。
go_bp <- run_go("BP")
# 【GO CC 富集】Cellular Component，主要解释候选基因定位于哪些细胞组分。
go_cc <- run_go("CC")
# 【GO MF 富集】Molecular Function，主要解释候选基因具有哪些分子功能。
go_mf <- run_go("MF")

# 【KEGG 富集】分析候选基因富集到哪些 KEGG 通路。
# organism = hsa 表示人类。
kegg <- clusterProfiler::enrichKEGG(
  gene = entrez_ids,
  organism = "hsa",
  keyType = "kegg",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1
)
kegg <- clusterProfiler::setReadable(kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

# 【函数说明】把富集分析结果对象转换成普通数据框。
# 同时计算 GeneRatioNumeric、BgRatioNumeric，并标记是否达到 p.adjust 阈值。
enrich_to_df <- function(obj, category_name) {
  df <- as.data.frame(obj)
  if (nrow(df) == 0) {
    return(data.frame())
  }
  df %>%
    mutate(
      Category = category_name,
      GeneRatioNumeric = vapply(
        GeneRatio,
        function(x) {
          parts <- strsplit(x, "/", fixed = TRUE)[[1]]
          as.numeric(parts[1]) / as.numeric(parts[2])
        },
        numeric(1)
      ),
      BgRatioNumeric = vapply(
        BgRatio,
        function(x) {
          parts <- strsplit(x, "/", fixed = TRUE)[[1]]
          as.numeric(parts[1]) / as.numeric(parts[2])
        },
        numeric(1)
      ),
      Significant = p.adjust < P_ADJUST_CUTOFF
    )
}

# 【整理 GO BP 结果】把 clusterProfiler 输出对象转换成普通数据框，便于保存和绘图。
go_bp_df <- enrich_to_df(go_bp, "GO Biological Process")
# 【整理 GO CC 结果】把 GO CC 富集结果转换成数据框。
go_cc_df <- enrich_to_df(go_cc, "GO Cellular Component")
# 【整理 GO MF 结果】把 GO MF 富集结果转换成数据框。
go_mf_df <- enrich_to_df(go_mf, "GO Molecular Function")
# 【整理 KEGG 结果】把 KEGG 富集结果转换成数据框。
kegg_df <- enrich_to_df(kegg, "KEGG")

# 【输出文件】保存所有 GO BP 富集结果，不只包含显著条目。
# 【输出文件】保存所有 GO BP 富集结果，不只包含显著条目。
write.csv(go_bp_df, file.path(OUTPUT_DIR, "GO_BP_enrichment_all_results.csv"), row.names = FALSE)
# 【输出文件】保存所有 GO CC 富集结果。
# 【输出文件】保存所有 GO CC 富集结果。
write.csv(go_cc_df, file.path(OUTPUT_DIR, "GO_CC_enrichment_all_results.csv"), row.names = FALSE)
# 【输出文件】保存所有 GO MF 富集结果。
# 【输出文件】保存所有 GO MF 富集结果。
write.csv(go_mf_df, file.path(OUTPUT_DIR, "GO_MF_enrichment_all_results.csv"), row.names = FALSE)
# 【输出文件】保存所有 KEGG 富集结果。
# 【输出文件】保存所有 KEGG 富集结果。
write.csv(kegg_df, file.path(OUTPUT_DIR, "KEGG_enrichment_all_results.csv"), row.names = FALSE)

write.csv(
  go_bp_df %>% filter(p.adjust < P_ADJUST_CUTOFF),
  file.path(OUTPUT_DIR, "GO_BP_enrichment_significant_padj0.05.csv"),
  row.names = FALSE
)
write.csv(
  go_cc_df %>% filter(p.adjust < P_ADJUST_CUTOFF),
  file.path(OUTPUT_DIR, "GO_CC_enrichment_significant_padj0.05.csv"),
  row.names = FALSE
)
write.csv(
  go_mf_df %>% filter(p.adjust < P_ADJUST_CUTOFF),
  file.path(OUTPUT_DIR, "GO_MF_enrichment_significant_padj0.05.csv"),
  row.names = FALSE
)
write.csv(
  kegg_df %>% filter(p.adjust < P_ADJUST_CUTOFF),
  file.path(OUTPUT_DIR, "KEGG_enrichment_significant_padj0.05.csv"),
  row.names = FALSE
)

# 【合并 GO 结果】把 BP、CC、MF 三类 GO 结果合并到一个表中。
combined_go_df <- bind_rows(go_bp_df, go_cc_df, go_mf_df)
# 【合并 GO 和 KEGG】把所有 GO 与 KEGG 结果合并，方便总览。
combined_all_df <- bind_rows(combined_go_df, kegg_df)

write.csv(
  combined_go_df,
  file.path(OUTPUT_DIR, "GO_enrichment_all_results_combined.csv"),
  row.names = FALSE
)
write.csv(
  combined_all_df,
  file.path(OUTPUT_DIR, "GO_KEGG_enrichment_all_results_combined.csv"),
  row.names = FALSE
)

# 【结果汇总表】统计输入基因数、成功映射基因数、未映射基因数，以及各类显著富集条目数量。
summary_df <- data.frame(
  Analysis = c("Input genes", "Mapped ENTREZ genes", "Unmapped genes", "GO BP padj<0.05", "GO CC padj<0.05", "GO MF padj<0.05", "KEGG padj<0.05"),
  Count = c(
    length(gene_symbols),
    length(entrez_ids),
    length(unmapped_genes),
    sum(go_bp_df$p.adjust < P_ADJUST_CUTOFF, na.rm = TRUE),
    sum(go_cc_df$p.adjust < P_ADJUST_CUTOFF, na.rm = TRUE),
    sum(go_mf_df$p.adjust < P_ADJUST_CUTOFF, na.rm = TRUE),
    sum(kegg_df$p.adjust < P_ADJUST_CUTOFF, na.rm = TRUE)
  )
)

write.csv(
  summary_df,
  file.path(OUTPUT_DIR, "Networkgenes_GO_KEGG_summary.csv"),
  row.names = FALSE
)

# 【函数说明】筛选用于绘图的前 N 个富集条目。
# 如果存在显著条目，优先展示显著条目；否则展示排序靠前的非显著条目。
select_plot_terms <- function(df, n = SHOW_N, prefer_significant = TRUE) {
  if (nrow(df) == 0) {
    return(df)
  }

  plot_df <- df
  if (prefer_significant && any(plot_df$p.adjust < P_ADJUST_CUTOFF, na.rm = TRUE)) {
    plot_df <- plot_df %>% filter(p.adjust < P_ADJUST_CUTOFF)
  }

  plot_df %>%
    arrange(p.adjust, pvalue, desc(Count)) %>%
    slice_head(n = min(n, nrow(.))) %>%
    mutate(
      DescriptionWrapped = stringr::str_wrap(Description, width = 48),
      DescriptionWrapped = forcats::fct_reorder(DescriptionWrapped, GeneRatioNumeric)
    )
}

# 【函数说明】绘制单类 GO 或 KEGG 的气泡图。
# 横轴是 Gene ratio，点大小表示 Count，颜色表示 -log10(p.adjust)。
make_dotplot <- function(df, title_text, filename, n = SHOW_N) {
  plot_df <- select_plot_terms(df, n = n)
  if (nrow(plot_df) == 0) {
    return(invisible(NULL))
  }

  p <- ggplot(
    plot_df,
    aes(x = GeneRatioNumeric, y = DescriptionWrapped)
  ) +
    geom_point(aes(size = Count, color = -log10(p.adjust)), alpha = 0.92) +
    scale_color_gradient(
      low = color_control,
      high = color_disease,
      name = expression(-log[10]("padj"))
    ) +
    scale_size_continuous(range = c(3, 8), name = "Gene count") +
    labs(
      title = title_text,
      subtitle = paste0("Top ", nrow(plot_df), " terms; color palette matched to previous figures"),
      x = "Gene ratio",
      y = NULL
    ) +
    theme_enrich()

  save_plot_pair(p, filename, width = 8.8, height = max(4.8, 0.34 * nrow(plot_df) + 2.2))
}

# 【函数说明】绘制单类 GO 或 KEGG 的柱状图。
# 横轴是 -log10(BH adjusted P)，越大说明富集显著性越强。
make_barplot <- function(df, title_text, filename, n = SHOW_N) {
  plot_df <- select_plot_terms(df, n = n)
  if (nrow(plot_df) == 0) {
    return(invisible(NULL))
  }

  plot_df <- plot_df %>%
    mutate(DescriptionWrapped = forcats::fct_reorder(DescriptionWrapped, -log10(p.adjust)))

  p <- ggplot(
    plot_df,
    aes(x = -log10(p.adjust), y = DescriptionWrapped, fill = -log10(p.adjust))
  ) +
    geom_col(width = 0.72, color = "white", linewidth = 0.25) +
    scale_fill_gradient(
      low = color_control,
      high = color_disease,
      name = expression(-log[10]("padj"))
    ) +
    labs(
      title = title_text,
      subtitle = paste0("Top ", nrow(plot_df), " terms"),
      x = expression(-log[10]("BH adjusted P")),
      y = NULL
    ) +
    theme_enrich()

  save_plot_pair(p, filename, width = 8.8, height = max(4.8, 0.34 * nrow(plot_df) + 2.2))
}

# 【函数说明】绘制 GO BP、CC、MF 三类综合气泡图。
# 使用 facet 分面展示不同 GO 类别。
make_go_combined_dotplot <- function(df) {
  plot_df <- df %>%
    group_by(Category) %>%
    group_modify(~ select_plot_terms(.x, n = 10)) %>%
    ungroup()

  if (nrow(plot_df) == 0) {
    return(invisible(NULL))
  }

  plot_df <- plot_df %>%
    mutate(
      DescriptionWrapped = stringr::str_wrap(Description, width = 42),
      DescriptionWrapped = forcats::fct_reorder(DescriptionWrapped, GeneRatioNumeric)
    )

  p <- ggplot(
    plot_df,
    aes(x = GeneRatioNumeric, y = DescriptionWrapped)
  ) +
    geom_point(aes(size = Count, color = -log10(p.adjust)), alpha = 0.92) +
    facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
    scale_color_gradient(
      low = color_control,
      high = color_disease,
      name = expression(-log[10]("padj"))
    ) +
    scale_size_continuous(range = c(2.5, 7.2), name = "Gene count") +
    labs(
      title = "GO enrichment of Networkgenes",
      subtitle = "BP, CC, and MF; BH adjusted P values",
      x = "Gene ratio",
      y = NULL
    ) +
    theme_enrich()

  save_plot_pair(p, "Figure_GO_BP_CC_MF_combined_dotplot", width = 9.8, height = 11.5)
}

# 【开始绘图】下面依次输出 GO BP、GO CC、GO MF 和 KEGG 的气泡图。
make_dotplot(go_bp_df, "GO Biological Process enrichment", "Figure_GO_BP_dotplot")
make_dotplot(go_cc_df, "GO Cellular Component enrichment", "Figure_GO_CC_dotplot")
make_dotplot(go_mf_df, "GO Molecular Function enrichment", "Figure_GO_MF_dotplot")
make_dotplot(kegg_df, "KEGG pathway enrichment", "Figure_KEGG_dotplot")

# 【开始绘制柱状图】下面依次输出 GO BP、GO CC、GO MF 和 KEGG 的条形图。
make_barplot(go_bp_df, "GO Biological Process enrichment", "Figure_GO_BP_barplot")
make_barplot(go_cc_df, "GO Cellular Component enrichment", "Figure_GO_CC_barplot")
make_barplot(go_mf_df, "GO Molecular Function enrichment", "Figure_GO_MF_barplot")
make_barplot(kegg_df, "KEGG pathway enrichment", "Figure_KEGG_barplot")

# 【GO 综合图】把 BP、CC、MF 放在同一张分面 dotplot 中展示。
make_go_combined_dotplot(combined_go_df)

# 【运行结束提示】如果看到这几行输出，说明 GO/KEGG 富集流程已完成。
cat("GO/KEGG enrichment finished.\n")
cat("Input genes: ", length(gene_symbols), "\n", sep = "")
cat("Mapped ENTREZ genes: ", length(entrez_ids), "\n", sep = "")
cat("Output directory: ", OUTPUT_DIR, "\n", sep = "")
print(summary_df)
