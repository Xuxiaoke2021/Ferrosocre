if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")
if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse")
library(GEOquery)
library(limma)
library(tidyverse)
setwd("TCGA_project")

# 1) 读表达矩阵（跳过前两行注释）
expr <- read.table("GSE16561_RAW.txt",
                   skip = 0, header = TRUE, sep = "\t", check.names = FALSE,
                   row.names = 1) %>% as.matrix()

# 2) 读临床信息（前两行就是样本描述）
meta <- readLines("GSE16561_RAW.txt", n = 2)
sampleID <- strsplit(meta[2], "\t")[[1]][-1]  # 去掉首列 "!Sample_title"
group    <- ifelse(grepl("Control|Normal", sampleID), "Control", "Stroke")

if (!requireNamespace("biomaRt")) BiocManager::install("biomaRt")
library(biomaRt)
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
gene_map <- getBM(attributes = c("hgnc_symbol", "illumina_humanref_8_v3"),
                  filters    = "illumina_humanref_8_v3",
                  values     = rownames(expr),
                  mart       = mart)




library(IlluminaHumanv3.db)
# 获取ACSL4对应的探针ID
probes <- select(IlluminaHumanv3.db, 
                 keys = "ACSL4", 
                 keytype = "SYMBOL", 
                 columns = "PROBEID")
print(probes)
# 加载表达矩阵（假设已下载）
load("GSE16561_RAW.txt")  # 替换为你的实际文件名

# 直接检查行名
if ("ILMN_1651229" %in% rownames(expr)) {
  print("探针 ILMN_1651229 存在于表达矩阵中")
  # 查看该探针的表达值（前5个样本）
  print(head(exp_matrix["ILMN_1651229", ], 5))
} else {
  print("探针 ILMN_1651229 不存在于表达矩阵中")
}
write.csv(exp_df, "GSE16561_expression.csv", row.names = FALSE)
exp_df <- as.data.frame(expr)
exp_df <- data.frame(
  Probe_ID = rownames(expr),  # 行名作为第一列
  expr,                       # 矩阵数据
  row.names = NULL,                  # 清除行名属性
  check.names = FALSE                # 保留特殊列名
)

# 导出
write.csv(exp_df, "expression_matrix.csv", row.names = FALSE)

library(readxl)     # 一次性安装
dat <- read_excel("新数据.xlsx")   # 把文件名换成你的
library(dplyr)
dat <- dat %>%
  mutate(
    ACSL4_z = scale(ACSL4)[,1],
    GPX4_z  = scale(GPX4)[,1],
    NFE2L2_z= scale(NFE2L2)[,1],
    FerroScore = 0.35*ACSL4_z - 0.30*GPX4_z - 0.35*NFE2L2_z
  )
library(tidyverse)
# 2️⃣ 分 3 级风险
dat <- dat %>%
  mutate(RiskLevel = cut(FerroScore,
                         breaks = quantile(FerroScore, probs = c(0, 1/3, 2/3, 1)),
                         labels = c("Low", "Medium", "High"),
                         include.lowest = TRUE))   # ← 关键

ggplot(dat, aes(x = RiskLevel, y = FerroScore, fill = RiskLevel)) +
  geom_boxplot() +
  scale_fill_manual(values = c("Low"   = "#4DAF4A",
                               "Medium"= "#FF7F00",
                               "High"  = "#E41A1C")) +
  labs(title = "FerroScore 分布（无结局）",
       x = "风险分组", y = "FerroScore") +
  theme_minimal()

# 4️⃣ 输出报告
write.csv(dat, "FerroScore_noOutcome.csv", row.names = FALSE)



library(psych)
alpha(dat[, c("ACSL4_z","GPX4_z","NFE2L2_z")])   # α≥0.7 说明内部一致
install.packages("psych", repos = "https://cloud.r-project.org")   # 官方备用镜像

install.packages("mice", repos = "https://cloud.r-project.org") 
library(mice)
set.seed(123)
alpha_nas <- function(prop) {
  tmp <- dat[, c("ACSL4_z","GPX4_z","NFE2L2_z")]
  tmp[sample(nrow(tmp), prop*nrow(tmp))] <- NA   # 随机置 NA
  alpha(tmp, na.rm = TRUE)$total[1]              # 返回 α
}
alpha_nas(0)  # 完整
alpha_nas <- function(prop) {
  tmp <- dat[, c("ACSL4_z","GPX4_z","NFE2L2_z")]
  idx <- sample(nrow(tmp), prop*nrow(tmp))   # 随机行
  tmp[idx, ] <- NA                           # 整行置 NA
  alpha(tmp, na.rm = TRUE)$total[1]
}
alpha_nas(0.05)
alpha_nas(0.10)
alpha_nas(0.20)


library(ggplot2)
prop_vec <- seq(0, 0.3, 0.05)
alpha_vec <- sapply(prop_vec, alpha_nas)
qplot(prop_vec, alpha_vec, geom = "line") +
  labs(x = "缺失比例", y = "Cronbach α") +
  geom_hline(yintercept = 0.7, linetype = 2, color = "red")

dat$RiskLevel <- cut(dat$FerroScore,
                     breaks = 3,            # 直接分成 3 等宽区间
                     labels = c("Low","Medium","High"),
                     include.lowest = TRUE)


expr <- read.table("GSE58294_series_matrix.txt",
                   skip = 1, header = TRUE, sep = "\t", check.names = FALSE,
                   row.names = 1) %>% as.matrix()

library(GEOquery)
gse <- getGEO(filename = "GSE58294_series_matrix.txt")[[1]]  # 自动处理注释
expr <- exprs(gse)
pdata <- pData(gse)  # 含 mRS

# 1. 安装镜像包（仅需一次）
if (!requireNamespace("AnnoProbe", quietly = TRUE))
  install.packages("AnnoProbe")

# 2. 用腾讯镜像直接下载 GSE58294
library(AnnoProbe)
gse <- geoChina("GSE58294", mirror = "tencent")[[1]]
expr <- exprs(gse)
pdata <- pData(gse)   # 含 mRS

genes <- c("ACSL4","GPX4","NFE2L2")
mat   <- expr[genes, , drop=FALSE] %>% t() %>% scale()
gse_df <- data.frame(
  Sample     = colnames(expr),
  FerroScore = 0.35*mat[,1] - 0.30*mat[,2] - 0.35*mat[,3],
  mRS        = as.numeric(pdata$`mRS_90day`)
)

genes <- c("ACSL4","GPX4","NFE2L2")
head(rownames(expr))               # 看行名到底是啥
length(intersect(rownames(expr), genes))

library(GEOquery)
gpl  <- getGEO("GPL570", destdir = ".")          # 只留对象本身
anno <- gpl@dataTable@table                      # 探针-基因映射表
probe2gene <- setNames(anno$`Gene Symbol`, anno$ID)

# 用映射得到的探针
probe <- probe2gene[probe2gene %in% genes]
expr3 <- expr[probe, , drop = FALSE]
genes <- c("ACSL4","GPX4","NFE2L2")
probes <- names(probe2gene)[probe2gene %in% genes]
length(probes)          # 应该返回 3

# 看看 expr 真正的行名长什么样
head(rownames(expr), 3)
# 再看看 probe 长什么样
head(probe, 3)
probes1 <- data.frame(probes)
# 假设 probe2gene 是 data.frame(ID = 探针名, SYMBOL = 基因名)
probe  <- probe2gene_df$ID[probe2gene_df$SYMBOL %in% c("ACSL4","GPX4","NFE2L2")]
expr3  <- expr[201106_at,1557418_at , 1557419_a_at
               ,202422_s_at,1567013_at,1567015_at,	
               201146_at,drop = FALSE]   # 现在不会再越界


# 假设 expr 是您的表达矩阵，并且行名是探针ID
probe_ids <- c("201106_at", "1557418_at", "1557419_a_at", "202422_s_at", "1567013_at", "1567015_at", "201146_at")

# 检查这些探针ID是否真的存在于表达矩阵的行名中
valid_probes <- probe_ids %in% rownames(expr)

# 如果所有探针ID都是有效的
if (all(valid_probes)) {
  expr3 <- expr[probe_ids, , drop = FALSE]
} else {
  # 如果有无效的探针ID，可以选择删除它们或进行错误处理
  warning("一些探针ID不存在于表达矩阵中")
  expr3 <- expr[probe_ids[valid_probes], , drop = FALSE]
}

# 查看结果
head(expr3)

write.csv(expr3, "GSE58294_expression.csv", row.names = FALSE)
# 描述性统计
summary(expr3)

# 可视化表达数据
library(ggplot2)
ggplot(data = expr3, aes(x = rownames(expr3), y = expr3[1, ])) + 
  geom_boxplot() +
  labs(title = "Expression Levels of Selected Genes", x = "Gene", y = "Expression Level")

clinical <- pData(gset[[1]])
if (!requireNamespace("ggplot", quietly = TRUE)) BiocManager::install("ggplot")
library(oligo)




library(ggplot)
ggplot(data = FerroScore_noOutcom改, aes(x = RiskLevel, fill = RiskLevel)) +
  geom_bar(position = "dodge") +
  labs(title = "Risk Level Distribution", x = "Risk Level", y = "Count")
cor.test(FerroScore_noOutcom改$FerroScore, FerroScore_noOutcom改$outcome)

# 安装必要的包（若未安装）
# install.packages("ggplot2")

library(ggplot2)

# 创建箱线图
ggplot(FerroScore_noOutcom改, aes(x = factor(outcome), y = FerroScore, fill = factor(outcome))) +
  geom_boxplot() +
  labs(title = "FerroScore Distribution by Outcome Group",
       x = "Outcome Group",
       y = "FerroScore") +
  scale_fill_discrete(name = "Outcome Group", 
                      labels = c("Group 0", "Group 1")) + # 根据实际标签修改
  theme_minimal() +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "red") # 添加均值点

ggplot(FerroScore_noOutcom改, aes(x = factor(outcome), y = FerroScore, fill = factor(outcome))) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white") + # 添加箱线图
  labs(title = "FerroScore Distribution by Outcome Group",
       x = "Outcome Group",
       y = "FerroScore") +
  scale_fill_discrete(name = "Outcome Group", 
                      labels = c("Group 0", "Group 1")) + # 根据实际标签修改
  theme_minimal() +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "red") # 添加均值点

library(tidyverse)
FerroScore_noOutcom改$outcome <- as.factor(FerroScore_noOutcom改$outcome)
levels(FerroScore_noOutcom改$outcome) <- c("NonEvent", "Event")
str(FerroScore_noOutcom改$outcome)
table(FerroScore_noOutcom改$outcome)
model <- glm(outcome ~ FerroScore, 
             data = FerroScore_noOutcom改, 
             family = binomial(link = "logit"))
exp(cbind(OR = coef(model), confint(model)))

FerroScore_noOutcom改$pred_prob <- predict(model, type = "response")
library(pROC)
library(ggplot2)
roc_obj <- roc(outcome ~ pred_prob, data = FerroScore_noOutcom改)
plot(roc_obj,
     legacy.axes = TRUE,  # 关键参数：确保横轴为FPR (1-Specificity)
     main = "Corrected ROC Curve",
     xlab = "False Positive Rate (1 - Specificity)",
     ylab = "True Positive Rate (Sensitivity)",
     col = "blue",
     print.auc = TRUE,
     auc.polygon = TRUE)
# 添加对角线参考线（随机猜测）
lines(x = c(0,1), y = c(0,1), col = "red", lty = 2)

# 添加图例
legend("bottomright", 
       legend = c(paste("Model (AUC =", round(auc, 3), ")"), "Random Guess"),
       col = c("blue", "red"),
       lty = c(1, 2),
       lwd = 2)       
cat("AUC值:", auc(roc_obj), "\n")
best_threshold <- coords(roc_obj, "best", ret = "threshold")
cat("最佳阈值:", best_threshold, "\n")
coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"))     
# 第五步：校准曲线（模型校准度评估）

# 安装 ResourceSelection 包（包含 hoslem.test）
install.packages("ResourceSelection")

# 加载包
library(ResourceSelection)
FerroScore_noOutcom改$outcome_num <- as.numeric(FerroScore_noOutcom改$outcome) - 1
hl_test <- hoslem.test(FerroScore_noOutcom改$outcome_num, 
                       FerroScore_noOutcom改$pred_prob, 
                       g = 10)
print(hl_test)

calibration_data <- data.frame(
  Outcome = as.numeric(FerroScore_noOutcom改$outcome) - 1,
  Predicted = FerroScore_noOutcom改$pred_prob
)
calibration_data$group <- cut(calibration_data$Predicted, 
                              breaks = quantile(calibration_data$Predicted, 
                                                probs = seq(0, 1, 0.1)),
                              include.lowest = TRUE)
cal_summary <- aggregate(cbind(Predicted, Outcome) ~ group, 
                         data = calibration_data, 
                         mean)
plot(cal_summary$Predicted, cal_summary$Outcome,
     xlim = c(0,1), ylim = c(0,1),
     xlab = "预测概率", ylab = "实际事件发生率",
     main = "模型校准曲线", col = "blue", pch = 19)
abline(0, 1, lty = 2)  # 添加参考线

install.packages("rmda")
library(rmda)
dca_data <- data.frame(outcome = as.numeric(FerroScore_noOutcom改$outcome) - 1, 
                       FerroScore = FerroScore_noOutcom改$pred_prob)
dca_model <- decision_curve(
  outcome ~ FerroScore,
  data = dca_data,
  fitted.risk = TRUE,
  thresholds = seq(0, 0.5, by = 0.01)  # 通常只显示0-0.5范围
)
plot_decision_curve(dca_model, 
                    curve.names = "FerroScore模型",
                    cost.benefit.axis = FALSE,
                    confidence.intervals = FALSE,
                    standardize = TRUE,
                    xlim = c(0, 0.5))
# 载入必要的库
install.packages("randomForest")
install.packages("xgboost")
library(randomForest)
library(xgboost)

# 随机森林模型
rf <- randomForest(outcome_num ~ FerroScore,
                   data = FerroScore_noOutcom改,
                   ntree = 500,
                   importance = TRUE)
FerroScore_noOutcom改$outcome_num <- as.numeric(as.factor(FerroScore_noOutcom改$outcome_num)) - 1 
str(FerroScore_noOutcom改$outcome_num) 

print(rf)                # OOB 误差
plot(rf)                 # 误差曲线
varImpPlot(rf)           # 变量重要性

FerroScore_noOutcom改$outcome_num <- factor(FerroScore_noOutcom改$outcome_num, levels = 0:1)
rf <- randomForest(outcome_num ~ FerroScore,
                   data = FerroScore_noOutcom改,
                   ntree = 500,
                   importance = TRUE)

library(xgboost)


# 3.1 数据格式
x <- as.matrix(FerroScore_noOutcom改[, "FerroScore", drop = FALSE])
y <- FerroScore_noOutcom改$outcome_num
FerroScore_noOutcom改$outcome_num <- as.integer(FerroScore_noOutcom改$outcome_num)
# 把 1/2 → 0/1
FerroScore_noOutcom改$outcome_num <- as.integer(FerroScore_noOutcom改$outcome_num)
# 把 1/2 → 0/1(FerroScore_noOutcom改$outcome_num) - 1
str(FerroScore_noOutcom改$outcome_num)   # 应该是 int 0 1
# 3.2 训练
xgb <- xgboost(data = x,
               label = y,
               nrounds = 200,
               objective = "binary:logistic",
               eval_metric = "auc",
               verbose = 0)

# 3.3 结果
library(pROC)
roc_obj <- roc(FerroScore_noOutcom改$outcome_num, FerroScore_noOutcom改$FerroScore)
pred_xgb <- predict(xgb, x)
roc_xgb  <- roc(y, pred_xgb)
plot(roc_xgb, print.auc = TRUE)
auc(roc_xgb)
plot(roc_xgb,
     legacy.axes = TRUE,
     print.auc = TRUE,
     main = "ROC Curve – XGBoost (FerroScore only)")
auc(roc_xgb)

# 3.4 解释性
library(lime)
explainer <- lime::lime(dat, xgb, bin_continuous = FALSE)
lime_res  <- lime::explain(dat, explainer, n_labels = 1, n_features = 3)
plot_features(lime_res)

# 计算皮尔逊相关系数
cor(FerroScore_noOutcom改$FerroScore, FerroScore_noOutcom改$outcome_num, method = "pearson")


library(caret)
library(pROC)
FerroScore_noOutcom改$outcome_num <- as.factor(FerroScore_noOutcom改$outcome_num)
train_control <- trainControl(method = "cv", number = 10)
tuneGrid <- expand.grid(nrounds = c(50, 100, 150),
                        max_depth = c(3, 6, 9),
                        eta = c(0.01, 0.1, 0.2),
                        gamma = c(0, 0.1, 0.2),
                        colsample_bytree = c(0.8, 0.9),
                        min_child_weight = c(1, 3, 5),
                        subsample = c(0.6, 0.8))

model <- train(outcome_num ~ FerroScore, data = FerroScore_noOutcom改, method = "xgbTree",
               trControl = train_control, tuneGrid = tuneGrid)
