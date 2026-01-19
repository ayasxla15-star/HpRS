#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(grid)   # for unit()
})

# args <- commandArgs(trailingOnly = TRUE)
# if (length(args) < 3) {
#   stop("Usage:\n  Rscript manhan_feature_gene.R <pyseer.txt> <group> <feature.xlsx> [MODEL]\n",
#        "Example:\n  Rscript manhan_feature_gene.R GC-IM_vs_AG-NAG_pyseer_results.txt GC-IM_vs_AG-NAG Supplementary_Table_S1.xlsx MODEL1\n")
# }

# /ifs1/User/yangbinVM/02.Software/miniconda3/bin/Rscript r.R AG_vs_NAG_pyseer_results.txt AG_vs_NAG Supplementary_Table_S1.xlsx MODEL3
# /ifs1/User/yangbinVM/02.Software/miniconda3/bin/Rscript r.R GC_vs_IM_pyseer_results.txt GC_vs_IM Supplementary_Table_S1.xlsx MODEL2
# /ifs1/User/yangbinVM/02.Software/miniconda3/bin/Rscript r.R GC-IM_vs_AG-NAG_pyseer_results.txt GC-IM_vs_AG-NAG Supplementary_Table_S1.xlsx MODEL1
# #MODEL3
# {
#   file <- "AG_vs_NAG_pyseer_results.txt"
#   group <- "AG_vs_NAG"
#   
#   feat_xlsx <- "Supplementary_Table_S1.xlsx"
#   feat_model <- "MODEL3"
# }
#MODEL2
{
  file <- "GC_vs_IM_pyseer_results.txt"
  group <- "GC_vs_IM"
  
  feat_xlsx <- "Supplementary_Table_S1.xlsx"
  feat_model <- "MODEL2"
}
#MODEL1
{
  file <- "GC-IM_vs_AG-NAG_pyseer_results.txt"
  group <- "GC-IM_vs_AG-NAG"
  
  feat_xlsx <- "Supplementary_Table_S1.xlsx"
  feat_model <- "MODEL1"
}


# file <- args[1]
# group <- args[2]
# feat_xlsx <- args[3]
# feat_model <- ifelse(length(args) >= 4, toupper(args[4]), NA)

base_size <- 11

# -------------------------
# 1) Read pyseer output
# -------------------------
dt <- fread(file)

pcol <- if ("lrt-pvalue" %in% names(dt)) "lrt-pvalue" else if ("lrt.pvalue" %in% names(dt)) "lrt.pvalue" else NA
if (is.na(pcol)) stop("Cannot find p-value column: expected 'lrt-pvalue' or 'lrt.pvalue'.")

if (!("variant" %in% names(dt))) stop("Cannot find column 'variant'.")
if (!("notes" %in% names(dt))) dt[, notes := NA_character_]

# ✅ 适配 CHR 含下划线的格式：CHR_BP_REF_ALT
# 例：NC_000915.1_346_C_T -> CHR=NC_000915.1, BP=346, REF=C, ALT=T
dt[, CHR := sub("^(.*)_([0-9]+)_([^_]+)_([^_]+)$", "\\1", variant)]
dt[, BP  := as.integer(sub("^(.*)_([0-9]+)_([^_]+)_([^_]+)$", "\\2", variant))]
dt[, REF := sub("^(.*)_([0-9]+)_([^_]+)_([^_]+)$", "\\3", variant)]
dt[, ALT := sub("^(.*)_([0-9]+)_([^_]+)_([^_]+)$", "\\4", variant)]
dt <- dt[!is.na(BP) & is.finite(BP)]

dt[, p := as.numeric(get(pcol))]
dt <- dt[is.finite(p) & !is.na(p)]
dt[p <= 0, p := 1e-300]
dt[p >= 1, p := 1 - 1e-16]

dt[, logp := -log10(p)]
dt[, BP_Mb := BP / 1e6]
dt[, is_bad := (notes == "bad-chisq")]

# -------------------------
# 2) Load features from xlsx and map gene labels
# -------------------------
if (!file.exists(feat_xlsx)) stop("Feature xlsx not found: ", feat_xlsx)

feat <- read_excel(feat_xlsx)

# 找 SNP 列：SNP_ID / variant / Variant
snp_col <- dplyr::case_when(
  "SNP_ID" %in% names(feat) ~ "SNP_ID",
  "variant" %in% names(feat) ~ "variant",
  "Variant" %in% names(feat) ~ "Variant",
  TRUE ~ NA_character_
)
if (is.na(snp_col)) stop("In xlsx, cannot find SNP column (SNP_ID / variant / Variant).")

# 找 gene 列：gene / Gene / GENE
gene_col <- dplyr::case_when(
  "gene" %in% names(feat) ~ "gene",
  "Gene" %in% names(feat) ~ "Gene",
  "GENE" %in% names(feat) ~ "GENE",
  TRUE ~ NA_character_
)
if (is.na(gene_col)) stop("In xlsx, cannot find gene column (gene / Gene / GENE).")

# 如果有 Model 列则可过滤
if ("Model" %in% names(feat) && !is.na(feat_model)) {
  feat$Model <- toupper(as.character(feat$Model))
  feat <- feat %>% filter(Model == feat_model)
}

feat_map <- feat %>%
  transmute(variant_key = as.character(.data[[snp_col]]),
            gene_label  = as.character(.data[[gene_col]])) %>%
  filter(!is.na(variant_key) & variant_key != "") %>%
  distinct(variant_key, .keep_all = TRUE)

# 将 feature 标记到 dt
dt[, is_feature := variant %in% feat_map$variant_key]
dt[, gene := NA_character_]
map_vec <- setNames(feat_map$gene_label, feat_map$variant_key)
dt[is_feature == TRUE, gene := map_vec[variant]]

# 输出匹配情况（可选，但很实用）
prefix <- gsub("[^A-Za-z0-9._-]", "_", group)
found <- intersect(feat_map$variant_key, dt$variant)
missing <- setdiff(feat_map$variant_key, found)
fwrite(data.table(found = found), paste0(prefix, "_features_found.tsv"), sep = "\t")
fwrite(data.table(missing = missing), paste0(prefix, "_features_missing.tsv"), sep = "\t")

# 用于标注的 data：只标注 features（全部）
lab_df <- dt[is_feature == TRUE]
lab_df <- lab_df[!is.na(gene) & gene != ""]  # 只标有 gene 的
# 如果你希望 gene 缺失时也标 variant，把上面这行注释掉，并加：
# lab_df[is.na(gene) | gene == "", gene := variant]

# -------------------------
# 3) Plot (以你给的样式为主)
# -------------------------
p1 <- ggplot(as.data.frame(dt), aes(x = BP_Mb, y = logp)) +
  geom_point(data = subset(as.data.frame(dt), is_bad & !is_feature),
             color = "grey55", alpha = 0.6, size = 0.6) +
  geom_point(data = subset(as.data.frame(dt), !is_bad & !is_feature),
             color = "#99b2d6", alpha = 0.8, size = 0.7) +
  geom_point(data = subset(as.data.frame(dt), is_feature),
             color = "hotpink2", alpha = 0.95, size = 2) +
  
  # ✅ 标注所有 xlsx feature 的 gene
  ggrepel::geom_text_repel(
    data = as.data.frame(lab_df),
    aes(label = gene),
    size = 3,
    color = "black",
    box.padding = 0.25,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.size = 0.25,
    segment.alpha = 0.6,
    max.overlaps = Inf
  ) +
  
  labs(
    x = bquote("Genomic position (Mb) on " * italic("H. pylori")),
    y = expression(-log[10](italic(p)))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  theme_classic(base_size = base_size) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 2),
    plot.subtitle = element_text(hjust = 0.5, size = base_size),
    axis.title = element_text(face = "bold", size = base_size + 1),
    axis.text = element_text(color = "black", size = base_size),
    axis.line = element_line(linewidth = 0.6, colour = "black"),
    axis.ticks = element_line(linewidth = 0.6, colour = "black"),
    axis.ticks.length = unit(0.20, "cm"),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.6),
    plot.margin = margin(8, 10, 8, 10),
    legend.position = "none",
    plot.background  = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA)
  )
p1
ggsave(paste0(prefix, "_manhattan_gene.png"), p1, width = 6, height = 3.2, dpi = 300,bg = "transparent")
ggsave(paste0(prefix, "_manhattan_gene.pdf"), p1, width = 6, height = 3.2)

cat("[done] Saved: ", paste0(prefix, "_manhattan_gene.png/pdf"), "\n")
cat("[done] Feature match tables: ", paste0(prefix, "_features_found.tsv / _features_missing.tsv"), "\n")
