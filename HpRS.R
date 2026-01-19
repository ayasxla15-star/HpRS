# 从保存的.RData文件中加载训练好的模型
load("MODEL1_seed27_RF.ml.RData")

# 获取选定的特征集
select_ft <- read.table("MODEL1_seed27_RF_selectfeature.txt", 
                        stringsAsFactors = FALSE)$V1

# 获取特征重要性
feature_import <- read.table("MODEL1_seed27_RF_importance.txt", 
                             header = TRUE, sep = "\t", row.names = 1)

# HpRS计算函数
calculate_HpRS <- function(vcf_file, model_name = "MODEL1_seed1_RF") {
  # 1. 加载模型和特征集
  load(paste0(model_name, ".ml.RData"))
  select_ft <- read.table(paste0(model_name, "_selectfeature.txt"), 
                          stringsAsFactors = FALSE)$V1
  
  # 2. 读取并预处理VCF数据（与训练时一致）
  data <- fread(vcf_file)
  colnames(data)[1] <- "CHROM"
  data <- as.data.frame(data)
  rownames(data) <- paste(data$CHROM, data$POS, data$REF, data$ALT, sep = "_")
  
  # 3. 提取特征SNP
  overfeature <- intersect(select_ft, rownames(data))
  sub_data <- as.data.frame(t(data[overfeature, ]))
  
  # 4. 确保列顺序与训练时一致
  sub_data <- sub_data[, select_ft, drop = FALSE]
  
  # 5. 使用保存的模型进行预测
  # 从mlr3对象中提取训练好的模型
  learner <- fs_result$learners[[1]]$model
  
  # 6. 计算预测概率（HpRS）
  # 注意：需要根据实际模型结构调整
  predictions <- predict(learner, newdata = sub_data, type = "prob")
  
  # 7. HpRS = 属于"Late"（IM/GC）的概率
  HpRS <- predictions[, "Late"]  # 或predictions[,2]，取决于类别顺序
  
  # 创建结果数据框
  result <- data.frame(
    SampleID = rownames(sub_data),
    HpRS = HpRS,
    Risk_Group = ifelse(HpRS > 0.52, "High", "Low")  # 0.52是您的cut-off
  )
  
  return(result)
}



# 创建包含阶段信息的HpRS数据框
hp_data <- data.frame(
  HpRS = c(pred_res$prob.positive, test_pred_res$prob.positive),
  # Stage = factor(rep(c("NAG", "AG", "IM", "GC"), 
  #                    times = c(167, 133, 110, 118)), 
  #                levels = c("NAG", "AG", "IM", "GC")),
  Dataset = c(rep("Training", nrow(pred_res)), 
              rep("Validation", nrow(test_pred_res)))
)

# 绘制分阶段箱线图
library(ggplot2)
library(ggpubr)

test_pred_res1
write.table(test_pred_res1,"/ifs1/User/songxiuling/01.project/86/99.diseaseWGS/07.pyseer/99/04.modelSelect/RF/01seed27/03.HpRS/test_pred_res1.txt",sep = "\t",quote = F,row.names = F,col.names = T)
setwd("E:/博士/03.HP/06.Hp全基因组/00.selfAnalysis/07.pyseer/03.HpRS")
test_pred_res1 <- read.table("test_pred_res1.txt",header = T,stringsAsFactors = F,sep = "\t",quote = "")
test_pred_res1$groups <- factor(test_pred_res1$groups,levels = c("NAG","AG","IM","GC"))
s <- read.table("seed_27_group.xls",header = T,stringsAsFactors = F,sep = "\t")
head(test_pred_res1)
colnames(s)[1] <- "sample"
test_pred_res1 <- merge(test_pred_res1,s,by="sample")
head(test_pred_res1)
p1 <- ggplot(test_pred_res1%>%filter(group.x=="validation"), aes(x = truth , y = prob.negative, fill = groups)) +
  geom_violin(alpha = 0.6, scale = "width", width = 0.7) +
  # geom_boxplot(width = 0.7, alpha = 0.8, outlier.shape = NA) +
  geom_boxplot(width = 0.1, alpha = 0.6, outlier.shape = NA, 
               position = position_dodge(0.7)) +
  # 
  # geom_boxplot(outlier.shape = NA, alpha = 0.2) +
  # geom_jitter(aes(color = groups),
  #             color="black",
  #             position = position_jitterdodge(
  #               jitter.width = 0.5,
  #               dodge.width = 0.7
  #             ),
  #             alpha = 1, size = 3) +
  # geom_point()+
  # geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  geom_hline(yintercept = 0.52, linetype = "dashed", color = "darkred", size = 0.8) +
  scale_fill_manual(values = top_col) +
  scale_color_manual(values = top_col) +
  
  labs(x = "Correa Stage", y = "HpRS", 
       title = "") +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'right',
        plot.title = element_text(hjust = 0.5),
        
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))+
  NULL
p1


top_col <- c("NAG"="#2196F3","AG"="#FFEB3B","IM"="#E91E63","0"="#FFFFCC","GC"= "#CC9933","1"= "#336666" )          




# 按实际观察到的HpRS中位数顺序排列阶段
stage_order <- c( "NAG", "AG","IM", "GC")  # 您观察到的顺序

# 1. 准备数据
test_pred_res1$stage_ordered <- factor(test_pred_res1$groups, 
                                       levels = stage_order)

# 计算每个阶段的中位数和样本数
stage_summary <- test_pred_res1 %>%
  group_by(stage_ordered) %>%
  summarise(
    median_hprs = median(prob.negative, na.rm = TRUE),
    mean_hprs = mean(prob.negative, na.rm = TRUE),
    n = n(),
    se = sd(prob.negative, na.rm = TRUE) / sqrt(n())
  )



# 按实际观察到的HpRS中位数顺序排列阶段
stage_order <- c("NAG", "AG","IM", "GC")  # 您观察到的顺序

# 1. 准备数据
test_pred_res1$stage_ordered <- factor(test_pred_res1$groups, 
                                       levels = stage_order)



library(ggsignif)

# 假设您的数据中有种群聚类信息（FastBAPS结果）
# 创建分面图
# "E:\博士\03.HP\06.Hp全基因组\00.selfAnalysis\18.finestructure\04.recombination\783sample.pca.gubbinpopulation.txt"
meta <-read.table("E:/博士/03.HP/06.Hp全基因组/00.selfAnalysis/18.finestructure/04.recombination/783sample.pca.gubbinpopulation.txt",header = T,stringsAsFactors = F,sep = "\t",check.names = F,comment.char = "")
head(meta)
meta <- meta%>%filter(ref=="Correa")
table(meta$fastbaps_L1,meta$ref)

dim(meta)
meta$sample <- meta$Assembly
head(test_pred_res1)
test_pred_res1 <- merge(test_pred_res1,meta,by="sample")
mycolors<-c('#14517C','#2F7FC1','#90BEDA','#007f54','#96C37D','#F3D266','#D8383A','#A87B50','#DA1C5C','#C497B2',
            "#C1CDC1","#008B8B","#EF8C3D","#509E3B","#F49994","red",
            '#A9B8C6')
p3 <- ggplot(test_pred_res1, aes(x = stage_ordered, y = prob.negative, fill = phylogenetic_population)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  # geom_jitter(width = 0.15, alpha = 0.5, size = 1, aes(color = phylogenetic_population)) +
  geom_hline(yintercept = 0.52, linetype = "dashed", color = "red", size = 0.5) +
  scale_color_manual(values = mycolors) +
  scale_fill_manual(values = mycolors) +
  labs(x = "Correa Stage", y = "HpRS",
       # title = "HpRS Pattern is Consistent Across Phylogenetic Lineages",
       # subtitle = "IM peak observed in all major H. pylori subpopulations"
       ) +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'right',
        plot.title = element_text(hjust = 0.5),
        
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))+
  NULL


top_col <- c("NAG"="#2196F3","AG"="#FFEB3B","IM"="#E91E63","0"="#FFFFCC","GC"= "#CC9933","1"= "#336666" )          

p2 <- ggplot(test_pred_res1, aes(x = fastbaps_L1, y = prob.negative, fill = truth)) +
    geom_violin(alpha = 0.6, scale = "width", width = 0.7) +
    # geom_boxplot(width = 0.7, alpha = 0.8, outlier.shape = NA) +
  geom_boxplot(width = 0.1, alpha = 0.8, outlier.shape = NA, 
               position = position_dodge(0.7)) +
  geom_hline(yintercept = 0.52, linetype = "dashed", color = "red", size = 0.5) +
  # scale_color_manual(values = top_col) +
  # scale_fill_manual(values = top_col) +
  labs(x = "Correa Stage", y = "HpRS",
       # title = "HpRS Pattern is Consistent Across Phylogenetic Lineages",
       # subtitle = "IM peak observed in all major H. pylori subpopulations"
       ) +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'right',
        plot.title = element_text(hjust = 0.5),
        
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))+
  NULL
p2
(p1+p2)/p3
getwd()
ggsave("HpRS_20260111.pdf",width = 14,height = 12)


final_plot <- plot_grid(plot_grid(p1, p2 ,ncol = 2, rel_widths = c(1, 1.6)),p3, ncol = 1)
final_plot
ggsave("HpRS_20260111.pdf",final_plot,width = 12,height = 7)

ggsave("HpRS-validation-fastbaps.png",width = 14,height = 5)

top_col <- c("NAG"="#2196F3","AG"="#FFEB3B","IM"="#E91E63","0"="#FFFFCC","GC"= "#CC9933","1"= "#336666" )          


p2_facet <- ggplot(test_pred_res1%>%filter(group.x=="validation"), aes(x = truth , y = prob.negative, 
                                       fill = truth )) +
  geom_violin(alpha = 0.7, scale = "width", width = 0.8) +
  geom_boxplot(width = 0.15, alpha = 0.8, outlier.shape = NA) +
  geom_hline(yintercept = 0.52, linetype = "dashed", color = "red", size = 0.5) +
  # scale_fill_manual(values = c("NAG" = "#4DBBD5FF", "AG" = "#00A087FF",
  #                              "IM" = "#E64B35FF", "GC" = "#3C5488FF")) +
  labs(x = "Correa Stage", y = "HpRS",
       title = "HpRS Distribution by Stage Across Different Populations") +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'right',
        plot.title = element_text(hjust = 0.5),
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))+
  facet_wrap(~ phylogenetic_population,ncol=6)  # 按种群分面
p2_facet
ggsave("HpRS_by_phylogenetic_population.png",width = 20,height = 8)

# 如果phylogenetic_population类别较多（如>5），使用分面
p3_facet <- ggplot(test_pred_res1, aes(x = stage_ordered, y = prob.negative, 
                                       fill = stage_ordered)) +
  geom_violin(alpha = 0.7, scale = "width", width = 0.8) +
  geom_boxplot(width = 0.15, alpha = 0.8, outlier.shape = NA) +
  geom_hline(yintercept = 0.52, linetype = "dashed", color = "red", size = 0.5) +
  scale_fill_manual(values = c("NAG" = "#4DBBD5FF", "AG" = "#00A087FF",
                               "IM" = "#E64B35FF", "GC" = "#3C5488FF")) +
  labs(x = "Correa Stage", y = "HpRS",
       title = "HpRS Distribution by Stage Across Different Populations") +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'right',
        plot.title = element_text(hjust = 0.5),
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))+
  facet_wrap(fastbaps_L1~ phylogenetic_population)  # 按种群分面
p3_facet

ggsave("HpRS_by_fastbaps_L1-phylogenetic_population.png",width = 20,height = 20)

p4_facet <- ggplot(test_pred_res1, aes(x = stage_ordered, y = prob.negative, 
                                       fill = stage_ordered)) +
  geom_violin(alpha = 0.7, scale = "width", width = 0.8) +
  geom_boxplot(width = 0.15, alpha = 0.8, outlier.shape = NA) +
  geom_hline(yintercept = 0.52, linetype = "dashed", color = "red", size = 0.5) +
  scale_fill_manual(values = c("NAG" = "#4DBBD5FF", "AG" = "#00A087FF",
                               "IM" = "#E64B35FF", "GC" = "#3C5488FF")) +
  labs(x = "Correa Stage", y = "HpRS",
       title = "HpRS Distribution by Stage Across Different Populations") +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'right',
        plot.title = element_text(hjust = 0.5),
        
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))+
  facet_wrap(~ fastbaps_L1 , nrow = 1)  # 按种群分面
p4_facet
ggsave("HpRS_by_fastbaps_L1.png",width = 20,height = 6)


xx <- test_pred_res1%>%filter(group.x=="validation")
xx
performance_data <- data.frame(
  fastbaps_group = c("fastbaps_L2", 
                     "fastbaps_L3", 
                     "fastbaps_L4", 
                     "fastbaps_L5", 
                     "fastbaps_L6"),
  n_samples = c(63, 47, 13, 33, 4),
  accuracy = c(0.841, 0.681, 0.462, 0.697, 0.75),
  precision = c(0.846, 0.724, 0.5, 0.857, NA),
  recall = c(0.579, 0.75, 0.714, 0.4, NA),
  f1_score = c(0.688, 0.737, 0.588, 0.545, NA),
  stringsAsFactors = FALSE
)

# 标记最好的性能（用于突出显示）
performance_data$highlight <- ifelse(performance_data$fastbaps_group == "fastbaps_L2",
                                     "Best Performance", "Other")


# ==============================
# 3. 创建准确率条形图（突出显示L2）
# ==============================
performance_data <- performance_data[performance_data$fastbaps_group %in%c("fastbaps_L2", 
                                                                          "fastbaps_L3", 
                                                                          "fastbaps_L4",
                                                                          "fastbaps_L5"),]
accuracy_plot <- ggplot(performance_data, aes(x = reorder(fastbaps_group, -accuracy), 
                                                     y = accuracy,fill = highlight)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", accuracy*100), 
                y = accuracy + 0.02), 
            size = 4.5, fontface = "bold") +
  geom_text(aes(label = paste0("n=", n_samples), 
                y = 0.05), 
            size = 4, color = "white", fontface = "bold") +
  scale_fill_manual(values = c("Best Performance" = "#E41A1C",
                               "Other" = "#377EB8")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1), expand = c(0, 0)) +
  labs(x = "Phylogenetic Cluster", 
       y = "Model Accuracy") +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'none',
        plot.title = element_text(hjust = 0.5),
        
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))
accuracy_plot
# ==============================
# 4. 创建地理分布堆叠条形图
# ==============================
# 颜色方案

# 为地理分布图创建数据（简化版）
geo_distribution <- table(xx$fastbaps_L1,xx$phylogenetic_population)
geo_distribution <- apply(geo_distribution, 1, function(x)x/sum(x))
library(reshape2)
geo_distribution <- melt(geo_distribution)
colnames(geo_distribution) <- c("region","fastbaps_group","proportion")

geo_distribution <- geo_distribution[geo_distribution$fastbaps_group%in%c("fastbaps_L2", 
                                                                          "fastbaps_L3", 
                                                                          "fastbaps_L4",
                                                                          "fastbaps_L5"),]
geo_distribution$fastbaps_group <- factor(geo_distribution$fastbaps_group,levels = c("fastbaps_L2", 
                                                                                     "fastbaps_L5",
                                                                                     "fastbaps_L3", 
                                                                                     "fastbaps_L4"))
geo_plot <- ggplot(geo_distribution, aes(x = fastbaps_group, y = proportion, fill = region)) +
  geom_bar(stat = "identity", position = "fill", width = 0.7) +
  scale_fill_manual(values = mycolors, name = "Geographic Origin") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(x = "Phylogenetic Cluster", 
       y = "Proportion of Strains") +
  theme(legend.title = element_blank(),
        panel.background = element_rect(fill = "transparent"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black"),
        axis.text.x = element_text(color = "black",size = 12,face = "bold"),
        axis.text.y = element_text(color = "black", size = 12,face = "bold"),
        axis.title.x = element_text(size = 12,face = "bold",hjust = 0.5),
        axis.title.y = element_text(size = 12,face = "bold",hjust = 0.5),
        legend.position = 'bottom',
        plot.title = element_text(hjust = 0.5),
        
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"))
geo_plot
combined_plot <- accuracy_plot + geo_plot +
  plot_layout(ncol = 2, widths = c(1, 1)) +
  # plot_annotation(
  #   title = "Population-Stratified Performance of the HpRS Model",
  #   subtitle = "Model shows highest accuracy in East Asian strains (Cluster 2) which aligns with regions of high gastric cancer burden",
  #   caption = "Figure 4D. Performance metrics were calculated on the independent validation cohort (n=160).\nCluster 6 (n=4) was excluded from visualization due to small sample size.",
  #   theme = theme(
  #     plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
  #     plot.subtitle = element_text(size = 12, hjust = 0.5, margin = margin(b = 10)),
  #     plot.caption = element_text(size = 9, hjust = 0, color = "gray40")
  #   )
  # ) +
  NULL
combined_plot
ggsave("validation.png",width = 12,height = 6)
ggsave("validation.pdf",width = 12,height = 6)










plot_data <- data %>%
  filter(!is.na(.data[[fastbaps_col]]), !is.na(prob.negative)) %>%
  mutate(truth_binary = ifelse(truth == "Late", "Late", "Early"))

if(nrow(plot_data) == 0) {
  cat(sprintf("没有有效数据用于 %s\n", fastbaps_col))
  return(NULL)
}
xx
# 创建箱线图
head(xx)
L2 <- xx[xx$fastbaps_L1=="fastbaps_L2",]
table(L2$truth,L2$response)
p <- ggplot(xx, aes(x = fastbaps_L1 , y = prob.negative, 
                           fill = truth )) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(aes(color = truth ), width = 0.2, alpha = 0.5, size = 1) +
  geom_hline(yintercept = 0.52, linetype = "dashed", color = "red", size = 0.5) +
  scale_fill_manual(values = c("Late" = "#E64B35FF", "Early" = "#4DBBD5FF")) +
  scale_color_manual(values = c("Late" = "#E64B35FF", "Early" = "#4DBBD5FF")) +
  # labs(x = fastbaps_col, y = "HpRS",
  #      title = sprintf("HpRS Distribution in Validation Set: %s", fastbaps_col),
  #      subtitle = "Dashed line: Risk cutoff = 0.52",
  #      fill = "True Class", color = "True Class") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")
p
# 保存
filename <- sprintf("%s_%s_distribution.png", output_prefix, fastbaps_col)
ggsave(filename, p, width = 10, height = 6, dpi = 300)

return(p)

