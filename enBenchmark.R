args <- commandArgs(trailingOnly=TRUE)
file = args[1]
group_file = args[2]
diff_file = args[3]
group1 = args[4]
group2 = args[5]

name = paste0(group1, "_vs_", group2)

library(mlr3)
library(mlr3verse)
library(data.table)
library(future)
library(dplyr)

# 数据读取和处理
data <- fread(file)
colnames(data)[1] <- "CHROM"
data <- as.data.frame(data)
rownames(data) <- paste(data$CHROM,data$POS,data$REF,data$ALT,sep="_")
group <- read.table(group_file, header = F, check.names = F, 
                    stringsAsFactors = F)
colnames(group) <- c("sample", "groups")
rownames(group) <- group$sample
group$groups <- ifelse(group$groups==1,group1,group2)
group <- subset(group, group$groups==group1 | group$groups==group2)

diff <- read.table(diff_file, header = T, row.names = 1,
                   check.names = F, stringsAsFactors = F)

oversam <- intersect(rownames(group), colnames(data))
overfeature <- intersect(rownames(diff), rownames(data))
sub_group <- group[oversam,]
sub_data <- as.data.frame(t(data[overfeature, oversam]))

data_group <- cbind(sub_data, sub_group,stringsAsFactors = FALSE)
data_group <- subset(data_group, select=-c(sample))

# 数据预处理
colnames(data_group) <- gsub("-","_", colnames(data_group))
data_converted <- data_group
snp_columns <- setdiff(names(data_group), "groups")
data_converted[snp_columns] <- lapply(data_group[snp_columns], as.numeric)

# 设置并行
set.seed(123)
future::plan("multisession", workers = 15)

# 创建任务
classif.task <- as_task_classif(data_converted, target = "groups", id="groups")
classif.task$col_roles$stratum = classif.task$col_roles$target

# 定义所有要比较的模型
all_learners <- list(
  rf = lrn("classif.ranger", predict_type = "prob", num.trees = 500, importance = "impurity"),
  svm_linear = lrn("classif.svm", predict_type = "prob", type = "C-classification", kernel = "linear"),
  svm_radial = lrn("classif.svm", predict_type = "prob", type = "C-classification", kernel = "radial"),
  xgboost = lrn("classif.xgboost", predict_type = "prob", nrounds = 100, max_depth = 6),
  glmnet_lasso = lrn("classif.glmnet", predict_type = "prob", alpha = 1),
  glmnet_ridge = lrn("classif.glmnet", predict_type = "prob", alpha = 0),
  glmnet_elastic = lrn("classif.glmnet", predict_type = "prob", alpha = 0.5),
  knn = lrn("classif.kknn", predict_type = "prob", k = 7),
  lda = lrn("classif.lda", predict_type = "prob"),
  qda = lrn("classif.qda", predict_type = "prob"),
  logreg = lrn("classif.log_reg", predict_type = "prob"),
  multinom = lrn("classif.multinom", predict_type = "prob"),
  naive_bayes = lrn("classif.naive_bayes", predict_type = "prob"),
  nnet = lrn("classif.nnet", predict_type = "prob", MaxNWts = 2000, size = 10)
)

# 优化的benchmark函数，包含特征选择
# 在benchmark函数中使用公平的特征选择
# 集成特征选择
ensemble_feature_selection <- function(train_task, top_features = 30) {
  methods <- c("rf", "univariate", "variance")
  all_selected_features <- list()
  
  for (method in methods) {
    if (method == "rf") {
      lrn_fs <- lrn("classif.ranger", importance = "impurity")
      lrn_fs$train(train_task)
      imp <- lrn_fs$importance()
      features <- names(sort(imp, decreasing = TRUE)[1:top_features])
    } else {
      features <- feature_selection_unbiased(train_task, top_features, method)
    }
    all_selected_features[[method]] <- features
  }
  
  # 投票选择特征
  feature_votes <- table(unlist(all_selected_features))
  selected_features <- names(sort(feature_votes, decreasing = TRUE)[1:min(top_features, length(feature_votes))])
  
  return(selected_features)
}
# 修改特征选择部分，使用模型无关的方法
feature_selection_unbiased <- function(train_task, top_features = 30, method = "univariate") {
  
  if (method == "univariate") {
    # 使用单变量统计检验（ANOVA F值）
    filter = flt("anova")
    filter$calculate(train_task)
    feature_scores = as.data.table(filter)
    selected_features = feature_scores[order(-score)][1:min(top_features, .N)]$feature
    
  } else if (method == "mrmr") {
    # 使用最小冗余最大相关（mRMR）
    filter = flt("mrmr")
    filter$calculate(train_task)
    feature_scores = as.data.table(filter)
    selected_features = feature_scores[1:min(top_features, .N)]$feature
    
  } else if (method == "variance") {
    # 使用方差筛选
    filter = flt("variance")
    filter$calculate(train_task)
    feature_scores = as.data.table(filter)
    selected_features = feature_scores[order(-score)][1:min(top_features, .N)]$feature
  }
  
  return(selected_features)
}
benchmark_fair <- function(task, learners_list, n_repeats = 10, top_features = 30, fs_strategy = "ensemble") {
  results <- list()
  
  for (i in 1:n_repeats) {
    set.seed(i)
    
    # 划分训练测试集
    split <- partition(task, ratio = 0.7, stratify = TRUE)
    train_task <- task$clone()$filter(split$train)
    test_task <- task$clone()$filter(split$test)
    
    # 根据策略选择特征
    if (fs_strategy == "ensemble") {
      selected_features <- ensemble_feature_selection(train_task, top_features)
    } else if (fs_strategy == "model_specific") {
      # 注意：这里我们为所有模型使用相同的特征集以保证公平比较
      selected_features <- feature_selection_unbiased(train_task, top_features, "univariate")
    } else {
      selected_features <- feature_selection_unbiased(train_task, top_features, fs_strategy)
    }
    
    # 使用相同的特征集训练所有模型
    train_task_fs <- train_task$clone()$select(selected_features)
    test_task_fs <- test_task$clone()$select(selected_features)
    
    # 训练并评估每个模型
    for (lrn_name in names(learners_list)) {
      tryCatch({
        learner <- learners_list[[lrn_name]]$clone()
        learner$train(train_task_fs)
        pred <- learner$predict(test_task_fs)
        
        # 记录结果...
        results[[paste0("repeat_", i, "_", lrn_name)]] <- list(
          repeat_id = i,
          learner = lrn_name,
          # auc = pred$score(msr("classif.auc")),
          # acc = pred$score(msr("classif.acc")),
          auc = pred$score(msr("classif.auc")),
          acc = pred$score(msr("classif.acc")),
          precision = pred$score(msr("classif.precision")),
          recall = pred$score(msr("classif.recall")),
          f1 = pred$score(msr("classif.fbeta")),
          sensitivity = pred$score(msr("classif.sensitivity")),
          specificity = pred$score(msr("classif.specificity")),
          n_features = length(selected_features),
          fs_method = fs_strategy
        )
      }, error = function(e) {
        cat("Error training", lrn_name, "in repeat", i, ":", e$message, "\n")
      })
    }
    
    cat("Completed repeat", i, "of", n_repeats, "with", fs_strategy, "feature selection\n")
  }
  
  return(results)
}
# 运行全面的benchmark
cat("Running comprehensive benchmark with all models and feature selection...\n")
benchmark_output <- benchmark_fair(classif.task, all_learners, n_repeats = 10)

# 整理结果
results_df <- do.call(rbind, lapply(benchmark_output, as.data.frame))
rownames(results_df) <- NULL

# 保存特征选择结果
if (length(benchmark_output$feature_selection) > 0) {
  feature_selection_df <- do.call(rbind, benchmark_output$feature_selection)
  write.table(feature_selection_df, paste0(name, "_feature_selection_details.txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

# results_df %>% filter(learner=="rf")
# results_df[order(results_df$auc),]

# 计算平均性能
avg_performance <- results_df %>%
  group_by(learner) %>%
  summarise(
    AUC_mean = mean(auc, na.rm = TRUE),
    AUC_sd = sd(auc, na.rm = TRUE),
    Accuracy_mean = mean(acc, na.rm = TRUE),
    Accuracy_sd = sd(acc, na.rm = TRUE),
    Precision_mean = mean(precision, na.rm = TRUE),
    Precision_sd = sd(precision, na.rm = TRUE),
    Recall_mean = mean(recall, na.rm = TRUE),
    Recall_sd = sd(recall, na.rm = TRUE),
    F1_mean = mean(f1, na.rm = TRUE),
    F1_sd = sd(f1, na.rm = TRUE),
    Sensitivity_mean = mean(sensitivity, na.rm = TRUE),
    Specificity_mean = mean(specificity, na.rm = TRUE),
    n_repeats = n(),
    success_rate = sum(!is.na(auc)) / n() * 100
  ) %>%
  arrange(desc(AUC_mean))

print("Comprehensive Benchmark Results:")
print(avg_performance)

# 保存详细结果
# results_df <- read.table("E:/博士/03.HP/06.Hp全基因组/00.selfAnalysis/07.pyseer/02.benchmark/GC-IM_vs_AG-NAG_all_models_benchmark.txt",header = T,stringsAsFactors = F,sep = "\t")
# results_df <- results_df %>%filter(learner!= "svm_radial")
write.table(results_df, paste0(name, "_all_models_benchmark.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
# write.table(avg_performance, paste0(name, "_all_models_benchmark.txt"),
#             sep = "\t", row.names = FALSE, quote = FALSE)
# 
# write.table(results_df, paste0(name, "_all_models_detailed_results.txt"),
#             sep = "\t", row.names = FALSE, quote = FALSE)
# 
# # 模型排名分析
# cat("\n=== Model Ranking Analysis ===\n")
# rank_analysis <- results_df %>%
#   filter(!is.na(auc)) %>%
#   group_by(repeat_id) %>%
#   mutate(auc_rank = rank(-auc)) %>%
#   group_by(learner) %>%
#   summarise(
#     avg_rank = mean(auc_rank),
#     rank_sd = sd(auc_rank),
#     best_rank = min(auc_rank),
#     worst_rank = max(auc_rank),
#     wins = sum(auc_rank == 1),
#     top3 = sum(auc_rank <= 3)
#   ) %>%
#   arrange(avg_rank)
# 
# print(rank_analysis)
# 
# # 性能一致性分析
# cat("\n=== Performance Consistency ===\n")
# consistency <- results_df %>%
#   group_by(learner) %>%
#   summarise(
#     auc_cv = sd(auc, na.rm = TRUE) / mean(auc, na.rm = TRUE) * 100,  # 变异系数
#     acc_cv = sd(acc, na.rm = TRUE) / mean(acc, na.rm = TRUE) * 100,
#     consistent_performance = mean(auc > 0.7, na.rm = TRUE) * 100  # 在多少比例中AUC>0.7
#   ) %>%
#   arrange(auc_cv)
# 
# print(consistency)
# 
# # # 可视化结果
# # if (require(ggplot2) && require(gridExtra)) {
# #   library(ggplot2)
# #   library(gridExtra)
# #   
# #   # AUC分布图
# #   p1 <- ggplot(results_df, aes(x = reorder(learner, auc, median, na.rm = TRUE), 
# #                                y = auc, fill = learner)) +
# #     geom_boxplot() +
# #     geom_jitter(width = 0.2, alpha = 0.6, size = 1) +
# #     labs(title = "AUC Distribution by Model", 
# #          x = "Model", y = "AUC") +
# #     theme_minimal() +
# #     theme(axis.text.x = element_text(angle = 45, hjust = 1),
# #           legend.position = "none")
# #   
# #   # 准确性分布图
# #   p2 <- ggplot(results_df, aes(x = reorder(learner, acc, median, na.rm = TRUE), 
# #                                y = acc, fill = learner)) +
# #     geom_boxplot() +
# #     geom_jitter(width = 0.2, alpha = 0.6, size = 1) +
# #     labs(title = "Accuracy Distribution by Model", 
# #          x = "Model", y = "Accuracy") +
# #     theme_minimal() +
# #     theme(axis.text.x = element_text(angle = 45, hjust = 1),
# #           legend.position = "none")
# #   
# #   # 排名热图
# #   rank_matrix <- results_df %>%
# #     filter(!is.na(auc)) %>%
# #     group_by(repeat_id) %>%
# #     mutate(rank = rank(-auc)) %>%
# #     group_by(learner, rank) %>%
# #     summarise(count = n()) %>%
# #     ungroup() %>%
# #     complete(learner, rank, fill = list(count = 0))
# #   
# #   p3 <- ggplot(rank_matrix, aes(x = factor(rank), y = learner, fill = count)) +
# #     geom_tile() +
# #     scale_fill_gradient(low = "white", high = "steelblue") +
# #     labs(title = "Model Ranking Heatmap",
# #          x = "Rank", y = "Model") +
# #     theme_minimal()
# #   
# #   # 保存所有图形
# #   combined_plot <- grid.arrange(p1, p2, p3, ncol = 2)
# #   ggsave(paste0(name, "_comprehensive_benchmark_plots.png"), combined_plot, 
# #          width = 16, height = 12, dpi = 300)
# # 
# # }
# 
# # 生成最终报告
# cat("\n=== FINAL BENCHMARK REPORT ===")
# cat("\nDataset:", name)
# cat("\nTotal samples:", nrow(data_converted))
# cat("\nTotal features:", ncol(data_converted) - 1)
# cat("\nGroup distribution:\n")
# print(table(data_converted$groups))
# cat("\nTop 5 models by AUC:\n")
# print(head(avg_performance, 5))
# cat("\nMost consistent models (lowest AUC CV):\n")
# print(head(consistency, 5))
# cat("\nBest performing models (most wins):\n")
# print(head(rank_analysis, 5))
# 
# # 保存总结报告
# sink(paste0(name, "_benchmark_summary.txt"))
# cat("BENCHMARK SUMMARY REPORT\n")
# cat("=======================\n\n")
# cat("Dataset:", name, "\n")
# cat("Date:", Sys.Date(), "\n\n")
# cat("TOP PERFORMING MODELS:\n")
# print(head(avg_performance, 5))
# cat("\nMOST CONSISTENT MODELS:\n")
# print(head(consistency, 5))
# cat("\nRANKING ANALYSIS:\n")
# print(head(rank_analysis, 5))
# sink()
# 
# cat("\nComprehensive benchmark completed successfully!\n")
# cat("Results saved to:", paste0(name, "_all_models_benchmark.txt"), "\n")
# cat("Detailed results saved to:", paste0(name, "_all_models_detailed_results.txt"), "\n")
# cat("Summary report saved to:", paste0(name, "_benchmark_summary.txt"), "\n")