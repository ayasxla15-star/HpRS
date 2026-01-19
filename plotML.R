## 三数据集验证结果综合可视化脚本（带ROC平滑）
## 功能: 绘制发表级图表，包含平滑ROC、性能指标柱状图和数据集专属分析

# 加载必要的库
library(ggplot2)
library(pROC)
library(dplyr)
library(tidyr)
library(gridExtra)
library(patchwork)
library(RColorBrewer)
library(scales)
library(cowplot)
setwd("E:/博士/03.HP/06.Hp全基因组/00.selfAnalysis/07.pyseer/07.outSet/BVBRC")

# 设置路径
result_dirs <- c(
  "model1_0.3_select_late",
  "model1_BVBRC_Late",
  "model1_SZ_select_late"
)

dataset_names <- c(
  "Internal hold-out",
  "External 1 (BVBRC)",
  "External 2 (Hospital)"
)
# 颜色方案 - 使用Set2调色板
colors <- brewer.pal(3, "Set2")

# 创建输出目录
output_dir <- "comprehensive_validation_analysis_smooth"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 1. 数据读取和预处理函数（加入平滑功能）
cat("开始读取和处理数据...\n")

read_and_process_data <- function(dir_path, dataset_name) {
  # 读取预测结果
  pred_file <- file.path(dir_path, "model1_predictions.csv")
  if (!file.exists(pred_file)) {
    stop(sprintf("预测文件不存在: %s", pred_file))
  }
  
  predictions <- read.csv(pred_file, stringsAsFactors = FALSE)
  
  # 检查必要列
  required_cols <- c("true_label", "predicted_label", "prob_Late")
  if (!all(required_cols %in% colnames(predictions))) {
    stop(sprintf("预测文件缺少必要列: %s", pred_file))
  }
  
  # 读取性能指标
  perf_file <- file.path(dir_path, "model1_performance.csv")
  if (!file.exists(perf_file)) {
    stop(sprintf("性能文件不存在: %s", perf_file))
  }
  
  performance <- read.csv(perf_file, stringsAsFactors = FALSE)
  
  # 读取混淆矩阵
  conf_file <- file.path(dir_path, "model1_confusion_matrix.txt")
  confusion_matrix <- NULL
  if (file.exists(conf_file)) {
    confusion_matrix <- read.table(conf_file, header = TRUE, row.names = 1, sep = "\t")
  }
  
  # 计算ROC数据 - 加入平滑处理
  prob_late <- predictions$prob_Late
  true_labels <- predictions$true_label
  true_numeric <- ifelse(true_labels == "Late", 1, 0)
  
  # 计算原始ROC
  roc_obj <- roc(true_numeric, prob_late, quiet = TRUE)
  
  # 方法1: 使用pROC的smooth函数平滑ROC曲线
  # 注意: smooth函数可能会改变AUC值，我们只用于可视化
  roc_smooth <- tryCatch({
    smooth(roc_obj, method = "binormal", n = 1000)
  }, error = function(e) {
    # 如果平滑失败，使用原始ROC
    warning(sprintf("数据集 %s ROC平滑失败: %s", dataset_name, e$message))
    roc_obj
  })
  
  # 提取平滑后的ROC数据
  roc_data <- data.frame(
    FPR = 1 - roc_smooth$specificities,
    Sensitivity = roc_smooth$sensitivities
  )
  
  # 按FPR排序
  roc_data <- roc_data[order(roc_data$FPR), ]
  
  # 如果平滑后的数据点太多，可以适当下采样
  if (nrow(roc_data) > 500) {
    idx <- seq(1, nrow(roc_data), length.out = 500)
    roc_data <- roc_data[idx, ]
  }
  
  # 方法2: 使用插值方法获得更平滑的曲线
  # 确保曲线从(0,0)到(1,1)
  if (nrow(roc_data) < 100) {
    # 使用线性插值增加数据点
    fpr_seq <- seq(0, 1, length.out = 200)
    sensitivity_interp <- approx(roc_data$FPR, roc_data$Sensitivity,
                                 xout = fpr_seq, method = "linear", rule = 2)$y
    roc_data <- data.frame(
      FPR = fpr_seq,
      Sensitivity = sensitivity_interp
    )
  }
  
  return(list(
    predictions = predictions,
    performance = performance,
    confusion_matrix = confusion_matrix,
    roc_data = roc_data,
    roc_obj = roc_obj, # 原始ROC对象，用于计算AUC
    roc_smooth = roc_smooth, # 平滑后的ROC对象
    dataset_name = dataset_name,
    n_samples = nrow(predictions),
    n_late = sum(true_labels == "Late"),
    n_early = sum(true_labels == "Early")
  ))
}

# 2. 读取所有数据集
data_list <- list()
for (i in 1:length(result_dirs)) {
  cat(sprintf("处理数据集 %d: %s\n", i, dataset_names[i]))
  data_list[[dataset_names[i]]] <- read_and_process_data(result_dirs[i], dataset_names[i])
}

# 3. 创建汇总ROC曲线图（所有数据集在一张图上）- 使用平滑数据
cat("创建汇总ROC曲线图（平滑版）...\n")

# 合并平滑后的ROC数据
roc_combined <- do.call(rbind, lapply(names(data_list), function(ds) {
  roc_data <- data_list[[ds]]$roc_data
  roc_data$Dataset <- ds
  return(roc_data)
}))

# 计算AUC标签（使用原始ROC计算AUC）
auc_labels <- sapply(names(data_list), function(ds) {
  data <- data_list[[ds]]
  auc_value <- auc(data$roc_obj) # 使用原始ROC计算AUC
  ci_auc <- tryCatch({
    ci.auc(data$roc_obj)
  }, error = function(e) {
    c(auc_value, auc_value, auc_value)
  })
  sprintf("%s\nAUC: %.3f (%.3f-%.3f)\nN=%d",
          ds, auc_value, ci_auc[1], ci_auc[3], data$n_samples)
})

# 创建平滑ROC曲线图
p_roc <- ggplot(roc_combined, aes(x = FPR, y = Sensitivity, color = Dataset)) +
  geom_line(size = 1.2, alpha = 0.9, lineend = "round", linejoin = "round") +
  geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1),
               color = "gray50", linetype = "dashed", size = 0.7, alpha = 0.6) +
  scale_color_manual(
    values = colors,
    labels = auc_labels
  ) +
  scale_x_continuous(
    breaks = seq(0, 1, 0.2),
    labels = percent_format(),
    expand = expansion(mult = c(0.02, 0.02)),
    limits = c(0, 1)
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    labels = percent_format(),
    expand = expansion(mult = c(0.02, 0.02)),
    limits = c(0, 1)
  ) +
  labs(
    x = "1 - Specificity",
    y = "Sensitivity",
    color = "Dataset"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11, lineheight = 1.2),
    legend.position = c(0.75, 0.25),
    legend.background = element_rect(fill = "white", color = "gray80"),
    panel.grid.major = element_line(color = "gray90", size = 0.5),
    panel.grid.minor = element_line(color = "gray95", size = 0.3),
    plot.margin = margin(15, 15, 15, 15)
  ) +
  guides(color = guide_legend(override.aes = list(size = 1.5)))

# 4. 创建性能指标柱状图
cat("创建性能指标柱状图...\n")

# 提取关键性能指标
extract_performance_metrics <- function(data) {
  perf_df <- data$performance
  # 重命名指标为友好名称
  metric_mapping <- c(
    "classif.acc" = "Accuracy",
    "classif.precision" = "Precision",
    "classif.recall" = "Recall",
    "classif.sensitivity" = "Sensitivity",
    "classif.specificity" = "Specificity",
    "classif.fbeta" = "F1-Score"
  )
  
  # 筛选和重命名
  perf_filtered <- perf_df %>%
    filter(metric %in% names(metric_mapping)) %>%
    mutate(
      metric = recode(metric, !!!metric_mapping),
      value = as.numeric(value)
    ) %>%
    select(metric, value)
  
  return(perf_filtered)
}

# 创建性能指标数据框
perf_all <- do.call(rbind, lapply(names(data_list), function(ds) {
  perf_df <- extract_performance_metrics(data_list[[ds]])
  perf_df$Dataset <- ds
  return(perf_df)
}))

# 确保指标顺序
metric_order <- c("Accuracy", "Precision", "Recall", "Sensitivity", "Specificity", "F1-Score")
perf_all$metric <- factor(perf_all$metric, levels = metric_order)
perf_all$Dataset <- factor(perf_all$Dataset, levels = dataset_names)

# 创建柱状图
p_perf_bar <- ggplot(perf_all, aes(x = metric, y = value, fill = Dataset)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8),
           width = 0.7, alpha = 0.85) +
  geom_text(aes(label = sprintf("%.3f", value)),
            position = position_dodge(width = 0.8),
            vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = colors) +
  scale_y_continuous(
    limits = c(0, 1.05),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = "Performance Metric",
    y = "Score",
    fill = "Dataset"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    legend.position = "bottom",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 11),
    panel.grid.major = element_line(color = "gray90", size = 0.5),
    panel.grid.minor = element_blank(),
    plot.margin = margin(15, 15, 15, 15)
  )

# 5. 为每个数据集创建独立的平滑ROC+混淆矩阵组合图
cat("为每个数据集创建独立的平滑ROC+混淆矩阵组合图...\n")

create_dataset_plots <- function(data, color) {
  ds_name <- data$dataset_name
  roc_data <- data$roc_data # 已经是平滑后的数据
  roc_obj <- data$roc_obj # 原始ROC对象用于计算AUC
  
  # 计算AUC和置信区间（使用原始ROC）
  auc_value <- auc(roc_obj)
  ci_auc <- tryCatch({
    ci.auc(roc_obj)
  }, error = function(e) {
    c(auc_value, auc_value, auc_value)
  })
  
  # 创建平滑ROC子图
  p_roc_single <- ggplot(roc_data, aes(x = FPR, y = Sensitivity)) +
    geom_line(color = color, size = 1.2, alpha = 0.9) +
    geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1),
                 color = "gray50", linetype = "dashed", size = 0.7, alpha = 0.6) +
    scale_x_continuous(
      breaks = seq(0, 1, 0.2),
      # labels = percent_format(),
      limits = c(0, 1)
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, 0.2),
      # labels = percent_format(),
      limits = c(0, 1)
    ) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +   # ✅关键：正方形
    
    labs(
      title = paste0(ds_name, ""),
      subtitle = sprintf("AUC = %.3f (%.3f-%.3f)\nN = %d (%d Late, %d Early)",
                         auc_value, ci_auc[1], ci_auc[3],
                         data$n_samples, data$n_late, data$n_early),
      x = "1 - Specificity",
      y = "Sensitivity",
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 13),
      panel.grid.major = element_line(color = "gray90", size = 0.5)
    )
  
  # 创建混淆矩阵子图（如果存在）
  confusion_matrix <- data$confusion_matrix
  if (!is.null(confusion_matrix) && nrow(confusion_matrix) > 0) {
    # 转换为长格式
    conf_long <- as.data.frame(as.table(as.matrix(confusion_matrix)))
    colnames(conf_long) <- c("True", "Predicted", "Count")
    
    # 计算百分比
    conf_long <- conf_long %>%
      group_by(True) %>%
      mutate(Percentage = Count / sum(Count) * 100) %>%
      ungroup()
    
    p_confusion <- ggplot(conf_long, aes(x = Predicted, y = True, fill = Percentage)) +
      geom_tile(color = "white", size = 1) +
      geom_text(aes(label = sprintf("%d\n(%.1f%%)", Count, Percentage)),
                color = "gray50", size = 5, fontface = "bold") +
      scale_fill_gradientn(
        colors = c("#2166ac", "#4393c3", "#92c5de", "#d1e5f0", "#f7f7f7",
                   "#fddbc7", "#f4a582", "#d6604d", "#b2182b"),
        limits = c(0, 100),
        name = "Percentage"
      ) +
      labs(
        title = "",
        # subtitle = "Row-normalized percentages",
        x = "Predicted Label",
        y = "True Label"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 13),
        legend.position = "none",
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 13),
        panel.grid = element_blank()
      ) +
      coord_equal()
    
    # 组合ROC和混淆矩阵
    combined <- p_roc_single / p_confusion +
      plot_layout(ncol = 1, widths = c(1, 1))
    
  } else {
    # 如果没有混淆矩阵，只返回ROC图
    combined <- p_roc_single
  }
  
  return(combined)
}

# 为每个数据集创建组合图
dataset_plots <- list()
for (i in 1:length(dataset_names)) {
  ds_name <- dataset_names[i]
  dataset_plots[[ds_name]] <- create_dataset_plots(data_list[[ds_name]], colors[i])
}
dataset_plots[[1]]
# 6. 创建AUC汇总表
cat("创建AUC汇总表...\n")

create_auc_table <- function(data_list) {
  auc_table <- data.frame(
    Dataset = character(),
    AUC = numeric(),
    AUC_lower = numeric(),
    AUC_upper = numeric(),
    Accuracy = numeric(),
    F1_Score = numeric(),
    Sensitivity = numeric(),
    Specificity = numeric(),
    N_samples = integer(),
    N_late = integer(),
    N_early = integer(),
    stringsAsFactors = FALSE
  )
  
  for (ds_name in names(data_list)) {
    data <- data_list[[ds_name]]
    
    # 计算AUC（使用原始ROC）
    auc_value <- auc(data$roc_obj)
    ci_auc <- tryCatch({
      ci.auc(data$roc_obj)
    }, error = function(e) {
      c(auc_value, auc_value, auc_value)
    })
    
    # 提取性能指标
    perf_df <- data$performance
    accuracy <- as.numeric(perf_df$value[perf_df$metric == "classif.acc"])
    f1_score <- as.numeric(perf_df$value[perf_df$metric == "classif.fbeta"])
    sensitivity <- as.numeric(perf_df$value[perf_df$metric == "classif.sensitivity"])
    specificity <- as.numeric(perf_df$value[perf_df$metric == "classif.specificity"])
    
    # 添加到表格
    auc_table <- rbind(auc_table, data.frame(
      Dataset = ds_name,
      AUC = auc_value,
      AUC_lower = ci_auc[1],
      AUC_upper = ci_auc[3],
      Accuracy = accuracy,
      F1_Score = f1_score,
      Sensitivity = sensitivity,
      Specificity = specificity,
      N_samples = data$n_samples,
      N_late = data$n_late,
      N_early = data$n_early
    ))
  }
  
  return(auc_table)
}

auc_table <- create_auc_table(data_list)

# 格式化表格
auc_table_formatted <- auc_table %>%
  mutate(
    AUC_CI = sprintf("%.3f (%.3f-%.3f)", AUC, AUC_lower, AUC_upper),
    Accuracy = sprintf("%.3f", Accuracy),
    F1_Score = sprintf("%.3f", F1_Score),
    Sensitivity = sprintf("%.3f", Sensitivity),
    Specificity = sprintf("%.3f", Specificity),
    Sample_Info = sprintf("%d (%d/%d)", N_samples, N_late, N_early)
  ) %>%
  select(Dataset, AUC_CI, Accuracy, F1_Score, Sensitivity, Specificity, Sample_Info)

# 保存表格
write.csv(auc_table_formatted,
          file.path(output_dir, "performance_summary_table.csv"),
          row.names = FALSE)

# 7. 创建综合布局
cat("创建综合布局...\n")

# 使用patchwork组合图形
row1 <- p_roc + p_perf_bar +
  plot_layout(ncol = 2, widths = c(1.2, 1))

final_plot <- patchwork::wrap_plots(dataset_plots[1:3], ncol = 3)

# 8. 保存所有图表
cat("保存所有图表...\n")

# 保存综合图
ggsave(file.path(output_dir, "comprehensive_analysis_smooth.png"),
       final_plot, width = 9, height = 6, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "comprehensive_analysis_smooth.pdf"),
       final_plot, width = 9, height = 6)
# 保存独立图表
ggsave(file.path(output_dir, "combined_roc_curves_smooth.png"),
       p_roc, width = 10, height = 7, dpi = 300, bg = "white")

ggsave(file.path(output_dir, "performance_metrics_barplot.png"),
       p_perf_bar, width = 10, height = 6, dpi = 300, bg = "white")
ggsave(file.path(output_dir, "performance_metrics_barplot.pdf"),
       p_perf_bar, width = 10, height = 4.5)

# 保存每个数据集的独立图
for (ds_name in names(dataset_plots)) {
  filename <- paste0("dataset_", gsub(" ", "_", tolower(ds_name)), "_analysis_smooth.png")
  ggsave(file.path(output_dir, filename),
         dataset_plots[[ds_name]], width = 12, height = 5, dpi = 300, bg = "white")
}

# 9. 可选：创建更平滑的ROC曲线（使用geom_smooth）
cat("创建geom_smooth版本的ROC曲线...\n")

# 使用geom_smooth进行局部回归平滑
p_roc_smooth_geom <- ggplot(roc_combined, aes(x = FPR, y = Sensitivity, color = Dataset)) +
  geom_smooth(method = "loess", span = 0.3, se = FALSE, size = 1.2, alpha = 0.9) +
  geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1),
               color = "gray50", linetype = "dashed", size = 0.7, alpha = 0.6) +
  scale_color_manual(
    values = colors,
    labels = auc_labels
  ) +
  scale_x_continuous(
    breaks = seq(0, 1, 0.2),
    labels = percent_format(),
    expand = expansion(mult = c(0.02, 0.02)),
    limits = c(0, 1)
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    labels = percent_format(),
    expand = expansion(mult = c(0.02, 0.02)),
    limits = c(0, 1)
  ) +
  labs(
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)",
    color = "Dataset",
    title = "ROC Curves with LOESS Smoothing"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11, lineheight = 1.2),
    legend.position = c(0.75, 0.25),
    legend.background = element_rect(fill = "white", color = "gray80"),
    panel.grid.major = element_line(color = "gray90", size = 0.5),
    panel.grid.minor = element_line(color = "gray95", size = 0.3),
    plot.margin = margin(15, 15, 15, 15)
  )

ggsave(file.path(output_dir, "roc_curves_loess_smooth.png"),
       p_roc_smooth_geom, width = 10, height = 7, dpi = 300, bg = "white")

# 10. 输出完成信息
# cat("\n" + strrep("=", 70) + "\n")
cat("脚本执行完成！\n")
# cat(strrep("=", 70) + "\n")
cat(sprintf("所有结果已保存到目录: %s\n", output_dir))
cat("\n生成的文件:\n")
cat("1. comprehensive_analysis_smooth.png - 综合布局图（平滑ROC）\n")
cat("2. combined_roc_curves_smooth.png - 汇总ROC曲线（平滑）\n")
cat("3. roc_curves_loess_smooth.png - LOESS平滑ROC曲线\n")
cat("4. performance_metrics_barplot.png - 性能指标柱状图\n")
cat("5. dataset_*_analysis_smooth.png - 各数据集详细分析图（平滑ROC）\n")
cat("6. performance_summary_table.csv - 性能汇总表格\n")
cat("\n平滑方法说明:\n")
cat("1. 使用pROC包的smooth函数进行二项式平滑\n")
cat("2. 使用线性插值确保曲线平滑\n")
cat("3. 可选LOESS局部回归平滑（仅用于可视化）\n")
cat("\n注意: AUC值使用原始ROC计算，平滑仅用于可视化\n")
# cat(strrep("=", 70) + "\n")
