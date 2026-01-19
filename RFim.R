#接627
feature <-readRDS("E:/博士/03.HP/06.Hp全基因组/00.selfAnalysis/07.pyseer/03.RF-feature/RF_feature.rds")
feature
setwd("E:/博士/03.HP/06.Hp全基因组/00.selfAnalysis/07.pyseer/03.RFmodel/")
file <- list.files(".",pattern = "RF_importance.txt")
file
f3 <- c()
for (i in 1:length(file)) {
  a <- read.table(file[i],header = T,stringsAsFactors = F,sep = "\t",row.names = 1)
  a$file <- file[i]
  f3 <- rbind(f3,a)
  
}
f3$file <- gsub("_seed27_RF_importance.txt","",f3$file)
f3
group <- read.table("seed_27_group.xls",header = T,stringsAsFactors = F)
head(group)
feature <-feature[,group$V1]

bulk <- c()
for(rr in c("NAG","AG","IM","GC")){
  tmp <- rowSums(feature[,group$V1[group$V2==rr]])/length(group$V1[group$V2==rr])
  bulk <- cbind(bulk,tmp)
}

colnames(bulk) <- c("NAG","AG","IM","GC")

f3

out <- cbind(f3,bulk)






df <- read.table("3model.snpEff.pFam.xls",header = F,stringsAsFactors = F,sep = "\t")
# dim(ff)
# df <- read.table("feature.snpEff.pFAM.txt", sep="\t", header=FALSE, quote="", fill=TRUE)

colnames(df) <- c(
  "CHROM","POS","POS2","snp_id","score","Model",
  "locus_tag","pfam","INFO"
)


df$effect     <- str_split_fixed(df$INFO, "\\|", 12)[, c(2)]
df$gene       <- str_split_fixed(df$INFO, "\\|", 12)[, c(4)]
df$hgvs_p     <- str_split_fixed(df$INFO, "\\|", 12)[, c(11)]
df$impact     <- str_split_fixed(df$INFO, "\\|", 12)[, c(3)]
df$ANN <- gsub("TYPE=snp;ANN=","",str_split_fixed(df$INFO, "\\|", 12)[, c(1)])

# ② Pfam 清洗
df$pfam <- as.character(df$pfam)

# ③ 定义功能分类（扩展版）
category_map <- list(
  motility = c("flagell", "MotA", "MotB", "fli", "flg", "flh"),
  chemotaxis = c("che", "mcp", "tlp"),
  outer_membrane_protein = c("hop", "hof", "omp", "bab", "sab"),
  urease = c("ureA","ureB","ureI","ureE","ureF","ureG","ureH"),
  metabolism = c("tkt","fab","glt","ileS","alaS","panC","trp","fum","pdx","corA"),
  replication_transcription = c("dna","rpo","rec","gyr","top","rps","rpl"),
  stress_response = c("gro","clp","hsp","sod","nth"),
  LPS = c("rfa","kds","kdt","lpx"),
  unknown = c()
)


head(out)
colnames(out)[1] <- "snp_id"

rfval <- merge(out,df,by=c("snp_id"),all.x=T)
dim(rfval)
View(rfval)

library(dplyr)
library(stringr)
library(tidyr)

df2 <- rfval %>%
  mutate(
    ALT = str_extract(snp_id, "[ACGT]$")
  ) %>%
  mutate(
    # 标记真正的非同义突变（排除 p.Ala39Ala 这种）
    is_real_missense =
      effect == "missense_variant" &
      ALT == ANN&
      !is.na(hgvs_p) &
      !grepl("^p\\.([A-Z][a-z]{2})\\d+\\1$", hgvs_p)
  )
df2 <- df2 %>%
  group_by(snp_id) %>%
  arrange(
    desc(is_real_missense),              # 真 missense 优先
    desc(effect == "missense_variant"),  # 再其次 missense
    desc(!is.na(pfam))                   # 有 Pfam 的优先（可选）
  ) %>%
  slice(1) %>%   # 一个 SNP 只保留一条
  ungroup()
# df2$C
df2 <- df2 %>%
  group_by(file, snp_id, gene, hgvs_p, effect, impact, score.x) %>%
  summarise(
    NAG = mean(NAG, na.rm = TRUE),
    AG  = mean(AG,  na.rm = TRUE),
    IM  = mean(IM,  na.rm = TRUE),
    GC  = mean(GC,  na.rm = TRUE),
    pfam = paste(unique(na.omit(pfam)), collapse = "; "),
    .groups = "drop"
  )
df2 <- df2 %>%
  mutate(
    snp_fmt = gsub(
      "^(.+?)_(\\d+)_([ACGT])_([ACGT])$",
      "\\1:\\2 \\3>\\4",
      snp_id
    ),
    label = ifelse(
      !is.na(gene) & !is.na(hgvs_p),
      paste0(gene, " [", hgvs_p, "]"),
      snp_fmt
    )
  )
df2$label[df2$snp_id=="NC_000915.1_1471277_A_G"] <- "HP_RS06945 [p.Gln54Glu]-"

df2 <- df2 %>%
  group_by(file) %>%
  arrange(desc(score.x), .by_group = TRUE) %>%
  mutate(label = factor(label, levels = rev(unique(label)))) %>%
  ungroup()
df_long <- df2 %>%
  pivot_longer(
    cols = c(NAG, AG, IM, GC),
    names_to = "Group",
    values_to = "Frequency"
  )
df_long$Group <-factor(df_long$Group,levels =  c("NAG","AG","IM","GC"))

df2 <- df2 %>%
  mutate(
    impact_level = case_when(
      effect == "missense_variant"   ~ "Missense",
      effect == "synonymous_variant" ~ "Synonymous",
      TRUE                           ~ "SNP position"
    )
  )
library(ggplot2)
df2 <- df2 %>%
  mutate(
    pfam_text_color = case_when(
      impact_level == "Missense"   ~ "white",
      impact_level == "Synonymous" ~ "#333333",
      impact_level == "SNP position" ~ "#333333",
      TRUE ~ "#333333"
    )
  )

p_score <- ggplot(
  df2,
  aes(x = score.x, y = label, fill = impact_level)
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.25
  ) +
  
  geom_text(
    aes(
      x = score.x - 0.15,
      label = pfam,
      color = pfam_text_color
    ),
    hjust = 1,
    size = 3,
    fontface = "bold",
    na.rm = TRUE
  ) +
  
  scale_color_identity() +
  
  scale_fill_manual(
    values = c(
      "SNP position" = "lightgrey",
      "Synonymous"   = "#DCEAF6",
      "Missense"     = "#08306B"
    )
  ) +
  
  facet_grid(file ~ ., scales = "free_y", space = "free_y") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y  = element_text(size = 10, face = "bold"),
    axis.text.x  = element_text(size = 11, face = "bold"),
    strip.text = element_text(face = "bold"),
    
    axis.title.x = element_text(size = 12, face = "bold"),
    plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = "none"
  )
p_score

p_freq <- ggplot(
  df_long,
  aes(x = Group, y = label, fill = Frequency)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(
      label = sprintf("%.2f", Frequency),
      color = Frequency > 0.6
    ),
    fontface = "bold",
    
    size = 3
  ) +
  scale_color_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#6a3d9a",
    name = "Mean frequency"
  ) +
  facet_grid(file ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.y  = element_blank(),
    axis.text.x  = element_text(size = 11, face = "bold"),
    
    axis.ticks.y = element_blank(),
    strip.text   = element_blank()
  )

library(patchwork)

final_plot <- p_score + p_freq +
  # plot_layout(widths = c(2, 2, 2))
  plot_layout(widths = c(1.75, 1))

final_plot
library(dplyr)
library(stringr)
library(tidyr)

df2 <- rfval %>%
  mutate(
    ALT = str_extract(snp_id, "[ACGT]$")
  ) %>%
  mutate(
    # 标记真正的非同义突变（排除 p.Ala39Ala 这种）
    is_real_missense =
      effect == "missense_variant" &
      ALT == ANN&
      !is.na(hgvs_p) &
      !grepl("^p\\.([A-Z][a-z]{2})\\d+\\1$", hgvs_p)
  )
df2 <- df2 %>%
  group_by(snp_id) %>%
  arrange(
    desc(is_real_missense),              # 真 missense 优先
    desc(effect == "missense_variant"),  # 再其次 missense
    desc(!is.na(pfam))                   # 有 Pfam 的优先（可选）
  ) %>%
  slice(1) %>%   # 一个 SNP 只保留一条
  ungroup()
# df2$C
df2 <- df2 %>%
  group_by(file, snp_id, gene, hgvs_p, effect, impact, score.x) %>%
  summarise(
    NAG = mean(NAG, na.rm = TRUE),
    AG  = mean(AG,  na.rm = TRUE),
    IM  = mean(IM,  na.rm = TRUE),
    GC  = mean(GC,  na.rm = TRUE),
    pfam = paste(unique(na.omit(pfam)), collapse = "; "),
    .groups = "drop"
  )
df2 <- df2 %>%
  mutate(
    snp_fmt = gsub(
      "^(.+?)_(\\d+)_([ACGT])_([ACGT])$",
      "\\1:\\2 \\3>\\4",
      snp_id
    ),
    label = ifelse(
      !is.na(gene) & !is.na(hgvs_p),
      paste0(gene, " [", hgvs_p, "]"),
      snp_fmt
    )
  )
df2$label[df2$snp_id=="NC_000915.1_1471277_A_G"] <- "HP_RS06945 [p.Gln54Glu]-"

df2 <- df2 %>%
  group_by(file) %>%
  arrange(desc(score.x), .by_group = TRUE) %>%
  mutate(label = factor(label, levels = rev(unique(label)))) %>%
  ungroup()
df_long <- df2 %>%
  pivot_longer(
    cols = c(NAG, AG, IM, GC),
    names_to = "Group",
    values_to = "Frequency"
  )
df_long$Group <-factor(df_long$Group,levels =  c("NAG","AG","IM","GC"))

df2 <- df2 %>%
  mutate(
    impact_level = case_when(
      effect == "missense_variant"   ~ "Missense",
      effect == "synonymous_variant" ~ "Synonymous",
      TRUE                           ~ "SNP position"
    )
  )
library(ggplot2)
df2 <- df2 %>%
  mutate(
    pfam_text_color = case_when(
      impact_level == "Missense"   ~ "white",
      impact_level == "Synonymous" ~ "#333333",
      impact_level == "SNP position" ~ "#333333",
      TRUE ~ "#333333"
    )
  )

p_score <- ggplot(
  df2,
  aes(x = score.x, y = label, fill = impact_level)
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.25
  ) +
  
  geom_text(
    aes(
      x = score.x - 0.15,
      label = pfam,
      color = pfam_text_color
    ),
    hjust = 1,
    size = 3,
    # fontface = "bold",
    na.rm = TRUE
  ) +
  
  scale_color_identity() +
  
  scale_fill_manual(
    values = c(
      "SNP position" = "lightgrey",
      "Synonymous"   = "#DCEAF6",
      "Missense"     = "#08306B"
    )
  ) +
  
  facet_grid(file ~ ., scales = "free_y", space = "free_y") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y  = element_text(size = 11),
    axis.text.x  = element_text(size = 11, face = "bold"),
    strip.text = element_text(face = "bold"),
    
    axis.title.x = element_text(size = 12, face = "bold"),
    plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.position = "none"
  )
p_score

p_freq <- ggplot(
  df_long,
  aes(x = Group, y = label, fill = Frequency)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(
      label = sprintf("%.2f", Frequency),
      color = Frequency > 0.6
    ),
    # fontface = "bold",
    
    size = 3
  ) +
  scale_color_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#6a3d9a",
    name = "Mean frequency"
  ) +
  facet_grid(file ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.y  = element_blank(),
    axis.text.x  = element_text(size = 11, face = "bold"),
    
    axis.ticks.y = element_blank(),
    strip.text   = element_blank()
  )

library(patchwork)

final_plot <- p_score + p_freq +
  # plot_layout(widths = c(2, 2, 2))
plot_layout(widths = c(1.5, 1))

final_plot

getwd()
ggsave("RF-funtion.png",width = 10,height = 8)
ggsave("RF-funtion.pdf",width = 10,height = 8)

openxlsx::write.xlsx(
  df2 %>%
    dplyr::rename(
      Model = file,
      SNP_ID = snp_id,
      RF_importance = score.x,
      Protein_change = hgvs_p,
      Variant_type = effect,
      Impact = impact,
      Pfam_domain = pfam,
      Freq_NAG = NAG,
      Freq_AG  = AG,
      Freq_IM  = IM,
      Freq_GC  = GC
    ),
  file = "Supplementary_Table_S1.xlsx",
  rowNames = FALSE
)

