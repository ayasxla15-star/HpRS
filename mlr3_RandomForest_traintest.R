library(future)
library(mlr3)
library(mlr3viz)
library(mlr3learners)
library(mlr3fselect)
library(mlr3filters)
library(ranger)
library(precrec)
library(ggplot2)
library(ggpubr)
library(pROC)
library(ROCR)
library(caTools)
library(data.table)
library(patchwork)

args <- commandArgs(trailingOnly=TRUE)

file = args[1]
group_file = args[2]
diff_file = args[3]
group1 = args[4]
group2 = args[5]

name = paste0(group1, "_vs_", group2, "_RF")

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


colnames(data_group) <- gsub("-","_", colnames(data_group))
colnames(data_group) <- gsub("/","_", colnames(data_group))
colnames(data_group) <- gsub("\\[","", colnames(data_group))
colnames(data_group) <- gsub("\\]","", colnames(data_group))
colnames(data_group) <- gsub(":","_", colnames(data_group))
colnames(data_group)[grepl("^7",colnames(data_group))] <- "X7SK__RNA__RNA"
#split train and test, 7:3
g1_idxs <- subset(data_group, data_group$groups == group1)
g2_idxs <- subset(data_group, data_group$groups == group2)

set.seed(121)
sample_1 = sample.split(rownames(g1_idxs),SplitRatio = 0.7)
sample_2 = sample.split(rownames(g2_idxs),SplitRatio = 0.7)

train1 = subset(rownames(g1_idxs),sample_1 ==TRUE)
test1 = subset(rownames(g1_idxs), sample_1 ==FALSE)
train2 = subset(rownames(g2_idxs),sample_2 ==TRUE)
test2 = subset(rownames(g2_idxs), sample_2 ==FALSE)

train <- c(train1, train2)
test <- c(test1, test2)

train_set <- data_group[train, ]
test_set <- data_group[test, ]
colnames(train_set)

#makeClassif train and feature select
set.seed(42)
future::plan("multisession",workers = 15)

classif.task = as_task_classif(train_set, target = "groups", id="groups")
cat("here")
classif.task$col_roles$stratum = classif.task$col_roles$target
classif.task
classif.lrn = lrn("classif.ranger", predict_type = "prob",importance = "impurity")
classif.lrn

rdesc = rsmp("repeated_cv", folds = 10, repeats = 10)
rdesc

r = resample(classif.task, classif.lrn, rdesc, store_models = TRUE)
measure = list(msr("classif.auc"),msr("classif.acc"),
               msr("classif.precision"), msr("classif.recall"),
               msr("classif.sensitivity"), msr("classif.specificity"),
               msr("classif.tpr"), msr("classif.fpr"))
r$aggregate(measure)

#feature importance filter
filter = flt("importance", learner = classif.lrn)
filter$calculate(classif.task)
filter = as.data.table(filter)

filter <- subset(filter, filter$score > 0)
if (nrow(filter) > 30) {
  filter <- filter[c(1:30), ]
}

fs_table <- train_set[,c(filter$feature, "groups")]
fs.task = as_task_classif(fs_table, target = "groups", id="groups")
fs.task$col_roles$stratum = fs.task$col_roles$target
fs.task

#feature select
afs = fselect(method = "sequential",task = fs.task,
              min_features=1, strategy="sfs",
              learner = classif.lrn,resampling = rdesc,
              measure = msr("classif.auc"),
              terminator = trm("stagnation", iters = 30, 
                               threshold = 0))
afs$result
afs$result_feature_set
afs$result_y

select_ft <- afs$result_feature_set
write.table(select_ft, paste0(name, "_selectfeature.txt"),
            sep = "\t", row.names = F, quote = F, col.names = F)

#final model
fs_table <- train_set[,c(select_ft, "groups")]
fs.task = as_task_classif(fs_table, target = "groups", id="groups")
fs.task$col_roles$stratum = fs.task$col_roles$target
fs.task

fs_result = resample(fs.task, classif.lrn, rdesc, store_models = TRUE)
fs_result$aggregate(measure)
fs_result$prediction()$confusion

mean_measure = as.data.frame(fs_result$aggregate(measure))

measures = fs_result$score(measure)[,c("resampling_id","iteration","classif.auc",
                                       "classif.acc","classif.precision",
                                       "classif.recall","classif.sensitivity",
                                       "classif.specificity")]

pred = fs_result$prediction()
pred_res = data.frame(row_ids=pred$row_ids,
                      truth=pred$truth, response=pred$response,
                      prob.positive=pred$prob[,1],
                      prob.negative=pred$prob[,2])

write.table(pred_res, paste0(name, "_Trainset_pred.txt"),
            sep = "\t", row.names = F, quote = F)

# predict test set
test_set = test_set[,c(select_ft, "groups")]
test.task = as_task_classif(test_set, target = "groups", id="groups")
test.task
test_result = classif.lrn$train(fs.task)$predict(test.task)
test_pred_res = data.frame(row_ids=test_result$row_ids,
                      truth=test_result$truth, 
                      response=test_result$response,
                      prob.positive=test_result$prob[,1],
                      prob.negative=test_result$prob[,2])

write.table(test_pred_res, paste0(name, "_Testset_pred.txt"),
            sep = "\t", row.names = F, quote = F)

#plot AUC
rocobj <- roc(pred_res$truth,pred_res[,4],auc = TRUE,
              ci=TRUE, print.auc=TRUE,direction=">",levels=c(fs.task$positive, fs.task$negative))
rocobj_test <- roc(test_pred_res$truth,test_pred_res[,4],auc = TRUE,
                   ci=TRUE, print.auc=TRUE,direction=">",levels=c(test.task$positive, test.task$negative))
ciobj <- ci.se(rocobj, specificities=seq(0, 1, 0.01))
auc <- auc(rocobj)[1]
auc_low <- ci(rocobj,of="auc")[1]
auc_high <- ci(rocobj,of="auc")[3]
auc_full <- paste0("Train set AUC = ",round(auc,digits = 3)," (",
                   round(auc_low,digits = 3),"-",round(auc_high,digits = 3),")")
auc_full
auc_print <- paste0(group1, "-", group2, " AUC = ",round(auc,digits = 3),"(95% CI:",
                    round(auc_low,digits = 3),"-",round(auc_high,digits = 3),")")

write.table(auc_print, paste0(name, "_AUC.txt"),
            sep = "\t", row.names = F, col.names = F, quote = F)

data_ci <- ciobj[1:101,1:3]
data_ci <- as.data.frame(data_ci)
x = as.numeric(rownames(data_ci))
data_ci <- data.frame(x,data_ci)

trainplot <- data.frame(rocobj$specificities, rocobj$sensitivities)
colnames(trainplot) <- c("Specificity","Sensitivity")
trainplot$method <- auc_full
testplot <- data.frame(rocobj_test$specificities, rocobj_test$sensitivities)
colnames(testplot) <- c("Specificity","Sensitivity")
testplot$method <- paste0("Validation set AUC = ",round(rocobj_test$auc, 3))
tt <- paste0(auc_print,"\t","Validation set AUC = ",round(rocobj_test$auc, 3))
write.table(tt, paste0(name, "_AUC.txt"),
            sep = "\t", row.names = F, col.names = F, quote = F)

classif_result <- rbind(trainplot, testplot, stringsAsFactors = FALSE)
#plot AUC

p1 <- ggplot(classif_result) +
  geom_path(aes(x = 1-Specificity, y = Sensitivity, color = method), linewidth=0.8) +
  theme_bw() +
  #scale_x_reverse()+
  scale_color_manual(values = c("#E64B35FF","#4DBBD5FF")) +
  geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1),
               color="darkgrey", linetype=6)+
  geom_ribbon(data = data_ci,aes(x=1-x,ymin=X2.5.,ymax=X97.5.),
              fill = 'grey',alpha=0.3)+
  labs(x="1-Specificity", y="Sensitivity", title = "ROC curve", color = "") +
  theme(plot.title=element_text(hjust=0.5),
        legend.position = c(0.68,0.15),
        legend.background = element_rect(fill=NA),
        panel.grid.major =element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = unit(c(0.5,0.5,0.5,0.5), "cm"),
        axis.text.x = element_text(color = "black",size = 12),
        axis.text.y = element_text(color = "black",size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14))

#ggsave(paste0(name, "_Train_Test_AUC.png"), p, width = 5, height = 5)
#ggsave(paste0(name, "_Train_Test_AUC.pdf"), p, width = 5, height = 5)

#feature importance
feature_import = flt("importance", learner = classif.lrn)
feature_import$calculate(fs.task)
feature_import = as.data.table(feature_import)

p2 <- ggbarplot(feature_import,
                x = "feature",
                y = "score",
                color = "#0073C2FF",
                fill = "#0073C2FF",
                rotate = TRUE,
                palette = "jco",
                sort.val = "asc",
                ylab = "RandomForest importance",
                xlab = "", legend="none") +
  theme(axis.text.x = element_text(size = 12, color = "black")) +
  theme(axis.text.y = element_text(size = 12, color = "black")) +
  theme(axis.title.y = element_text(size = 14, color = "black")) +
  theme(axis.title.x = element_text(size = 14, color = "black"))

write.table(feature_import, paste0(name,'_importance.txt'), sep = '\t', col.names = NA, quote = FALSE)
p4 <- p1+p2
ggsave(paste0(name, "_AUC_Feature.png"), p4, width = 10, height = 4.5)
ggsave(paste0(name, "_AUC_Feature.pdf"), p4, width = 10, height = 4.5)
