library(future)
library(mlr3)
library(mlr3viz)
library(mlr3learners)
library(mlr3fselect)
library(mlr3filters)
library(FSelectorRcpp)
library(kknn)
library(ranger)
library(precrec)
library(ggplot2)
library(ggpubr)
library(pROC)
library(ROCR)
library(RColorBrewer)
library(ggsci)
library(data.table)

args <- commandArgs(trailingOnly=TRUE)
# /ifs1/User/yangbinVM/02.Software/miniconda3/bin/Rscript 
# /ifs1/User/songxiuling/01.project/86/99.diseaseWGS/07.pyseer/99/mlr3_benchmark_11model.R 
# AG_vs_NAG_samples.vcf 
# AG_vs_NAG_pyseer_pheno.txt 
# AG_vs_NAG_significant_snps.txt 
# AG 
# NAG
file = "GC-IM_vs_AG-NAG_samples.vcf"
group_file ="GC-IM_vs_AG-NAG_pyseer_pheno.txt"
diff_file = "GC-IM_vs_AG-NAG_significant_snps.txt"
group1 = "GC-IM"
group2 = "AG-NAG"

file = args[1]
group_file = args[2]
diff_file = args[3]
group1 = args[4]
group2 = args[5]

name = paste0(group1, "_vs_", group2)

#read data and processing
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

#makeClassif
colnames(data_group) <- gsub("-","_", colnames(data_group))

set.seed(123)
future::plan("multisession",workers = 10)


data_converted <- data_group
snp_columns <- setdiff(names(data_group), "groups")  # 假设group是目标变量名
data_converted[snp_columns] <- lapply(data_group[snp_columns], as.numeric)

# 创建任务
classif.task <- as_task_classif(data_converted, target = "groups", id="groups")


# classif.task = as_task_classif(data_group, target = "groups", id="groups")
classif.task$col_roles$stratum = classif.task$col_roles$target
classif.task

learners = list(
  learner_lasso = lrn("classif.glmnet", predict_type = "prob"),
  learner_knn = lrn("classif.kknn", predict_type = "prob"),
  learner_lda = lrn("classif.lda", predict_type = "prob"),
  learner_logreg = lrn("classif.log_reg", predict_type = "prob"),
  learner_multinom = lrn("classif.multinom", predict_type = "prob"),
  learner_naive_bayes = lrn("classif.naive_bayes", predict_type = "prob"),
  # learner_nnet = lrn("classif.nnet", predict_type = "prob"),
  # learner_qda = lrn("classif.qda", predict_type = "prob"),
  learner_rf = lrn("classif.ranger", predict_type = "prob"),
  learner_svm = lrn("classif.svm", predict_type = "prob"),
  learner_xgboost = lrn("classif.xgboost", predict_type = "prob")
  
)
learners

rdesc = rsmp("repeated_cv", folds = 10, repeats = 10)
rdesc

measure = list(msr("classif.auc"),msr("classif.acc"),
               msr("classif.precision"), msr("classif.recall"),
               msr("classif.sensitivity"), msr("classif.specificity"),msr("classif.fbeta", beta = 1),
               msr("classif.tpr"), msr("classif.fpr"))

design = benchmark_grid(
  tasks = classif.task,
  learners = learners,
  resamplings = rdesc
)

bmr = benchmark(design, store_models = TRUE)
bmr$aggregate(measure)
results_agg = bmr$aggregate(measure)

# Create concise performance table
simple_table = results_agg[, c("learner_id", "classif.auc", "classif.acc", 
                               "classif.precision", "classif.recall","classif.fbeta")]
names(simple_table) = c("Model", "AUC", "Accuracy", "Precision", "Recall","F1")
# simple_table[-1] = round(simple_table[-1], 3)
simple_table = simple_table[order(-simple_table$AUC), ]

cat("=== Model Performance Ranking (Sorted by AUC) ===\n")
print(simple_table)
write.table(simple_table,paste0(name,"_modelPerformance.xls"),sep = "\t",quote = F,row.names = F,col.names = T)
# Best model
best_model = simple_table[1, ]
cat("\nBest Model:", best_model$Model, 
    "(AUC:", best_model$AUC, "Accuracy:", best_model$Accuracy, ")\n")

# dir.create(paste0(name,"_benchmark"))
# dir = paste0(name,"_benchmark")

classif_result <- data.frame()

for (i in 1:9) {
  
  lrn_name = bmr$resample_results$resample_result[[i]]$learner$id
  pred = bmr$resample_results$resample_result[[i]]$prediction()
  pred_res = data.frame(row_ids=pred$row_ids,
                        truth=pred$truth, response=pred$response,
                        prob.positive=pred$prob[,1],
                        prob.negative=pred$prob[,2])
  
  # write.table(pred_res, paste0(dir, "/", name, "_",lrn_name,"_pred.txt"),
  #             sep = "\t", row.names = F, quote = F)

  plot_data <- pred_res
  posi_label <- classif.task$positive
  
  library(PRROC)
  bg_rf_cv <- plot_data[plot_data$truth==posi_label, 4]
  fg_rf_cv <- plot_data[plot_data$truth!=posi_label, 4]
  roc_rf_cv <- roc.curve(bg_rf_cv, fg_rf_cv, curve = T,rand.compute = TRUE)
  roc_rf_cv$auc
  
  # pdf(paste0(dir, "/", name, "_",lrn_name, "_AUC_PRROC.pdf"), height = 5, width = 6)
  # plot(roc_rf_cv, rand.plot = TRUE,auc.main=FALSE,legend =4,lwd=5)
  # 
  # text(1.5, 0.1, paste('AUC =', ' ',round(roc_rf_cv$auc, digits = 3),
  #                       sep =""),  col='black')
  # dev.off()
  # 
  # png(paste0(dir, "/", name, "_",lrn_name, "_AUC_PRROC.png"), height = 5, width = 6,units="in", res=350)
  # plot(roc_rf_cv, rand.plot = TRUE,auc.main=FALSE,legend =4,lwd=5)
  # 
  # text(1.5, 0.1, paste('AUC =', ' ',round(roc_rf_cv$auc, digits = 3),
  #                      sep =""),  col='black')
  # dev.off()
  # 
  #plot data
  tmp <- as.data.frame(roc_rf_cv$curve)
  colnames(tmp) <- c("FPR","Sensitivity","threshold")
  tmp$method <- paste0(lrn_name," (AUC = ",round(roc_rf_cv$auc, 3),")")
  classif_result <- rbind(classif_result, tmp)
  #95% CI AUC
  
  rocobj <- roc(plot_data$truth,plot_data[,4],auc = TRUE,
                ci=TRUE, print.auc=TRUE) 
  ciobj <- ci.se(rocobj, specificities=seq(0, 1, 0.01))
  auc <- auc(rocobj)[1]
  auc_low <- ci(rocobj,of="auc")[1]
  auc_high <- ci(rocobj,of="auc")[3]
  auc_full <- paste0("AUC=",round(auc,digits = 3),"\n(",
                     round(auc_low,digits = 3),"-",round(auc_high,digits = 3),")")
  auc_full
  data_ci <- ciobj[1:101,1:3]
  data_ci <- as.data.frame(data_ci)
  x = as.numeric(rownames(data_ci))
  data_ci <- data.frame(x,data_ci)
  
  # p3 <- ggroc(rocobj,color="#0073C2FF",size=1.5)+theme_bw()+
  #   geom_segment(aes(x = 1, y = 0, xend = 0, yend = 1), 
  #                colour='grey', linetype = 'dotdash') +
  #   geom_ribbon(data = data_ci,aes(x=x,ymin=X2.5.,ymax=X97.5.), 
  #               fill = 'grey',alpha=0.3)+
  #   annotate("text",x = .2, y = .1, label = auc_full)+
  #   labs(x="Specificity", y="Sensitivity", title = "ROC curve") +
  #   theme(plot.title=element_text(hjust=0.5),
  #         legend.position = "none",
  #         panel.grid.major =element_blank(),
  #         panel.grid.minor = element_blank(),
  #         axis.text.x = element_text(color = "black",size = 12),
  #         axis.text.y = element_text(color = "black",size = 12),
  #         axis.title.x = element_text(size = 14),
  #         axis.title.y = element_text(size = 14))
  # 
  # ggsave(paste0(dir, "/", name, "_",lrn_name, "_AUC_CI.png"), p3, width = 5, height = 5)
  # ggsave(paste0(dir, "/", name, "_",lrn_name, "_AUC_CI.pdf"), p3, width = 5, height = 5)

}
write.table(classif_result,paste0(name, "_benchmark.mulAUC.txt"),sep = "\t",quote = F,row.names = F,col.names = T)
mycolors = c(pal_npg("nrc")(7),
             brewer.pal(name="Set3", n = 6))
# mycolors = mycolors[c(-8,-9)]

p <- ggplot(classif_result) + 
  geom_path(aes(x = FPR, y = Sensitivity, color = method), linewidth=1) +
  theme_bw() +
  scale_color_manual(values = mycolors) +
  geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), 
               color="darkgrey", linetype=6)+
  labs(x="FPR", y="Sensitivity", title = "ROC curve", color = "") +
  theme(plot.title=element_text(hjust=0.5),
        panel.grid.major =element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(color = "black",size = 12),
        axis.text.y = element_text(color = "black",size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14))

ggsave(paste0(name, "_mulAUC.png"), p, width = 7.5, height = 4.5)
ggsave(paste0(name, "_mulAUC.pdf"), p, width = 7.5, height = 4.5)
