# ==============================================================================
# Complete runnable preprocessing + PCA + clustering + EDA code
# ==============================================================================

rm(list = ls())

# ==============================================================================
# Step 0: Helper Functions
# ==============================================================================
while (!is.null(dev.list())) dev.off()
safe_divide <- function(x, y) {
  out <- rep(NA_real_, length(x))
  ok <- !is.na(x) & !is.na(y) & y != 0
  out[ok] <- x[ok] / y[ok]
  out
}

apply_pca_to_train_pred <- function(train_df, pred_df, vars, new_name) {
  vars <- vars[vars %in% names(train_df)]
  
  train_sub <- train_df[, vars, drop = FALSE]
  cc <- complete.cases(train_sub)
  
  if (sum(cc) < 5) {
    warning(paste("Not enough complete cases for PCA:", new_name))
    train_df[[new_name]] <- NA_real_
    pred_df[[new_name]] <- NA_real_
    return(list(train_df = train_df, pred_df = pred_df, pca_fit = NULL))
  }
  
  pca_fit <- prcomp(train_sub[cc, , drop = FALSE], scale. = TRUE)
  
  center <- pca_fit$center
  scalev <- pca_fit$scale
  rot1 <- pca_fit$rotation[, 1]
  
  # train score
  train_score <- rep(NA_real_, nrow(train_df))
  train_ok <- complete.cases(train_df[, vars, drop = FALSE])
  if (any(train_ok)) {
    train_scaled <- scale(train_df[train_ok, vars, drop = FALSE],
                          center = center, scale = scalev)
    train_score[train_ok] <- as.matrix(train_scaled) %*% rot1
  }
  
  # pred score
  pred_score <- rep(NA_real_, nrow(pred_df))
  pred_ok <- complete.cases(pred_df[, vars, drop = FALSE])
  if (any(pred_ok)) {
    pred_scaled <- scale(pred_df[pred_ok, vars, drop = FALSE],
                         center = center, scale = scalev)
    pred_score[pred_ok] <- as.matrix(pred_scaled) %*% rot1
  }
  
  train_df[[new_name]] <- train_score
  pred_df[[new_name]] <- pred_score
  
  list(train_df = train_df, pred_df = pred_df, pca_fit = pca_fit)
}

# ==============================================================================
# Step 1: Data Loading and Splitting
# ==============================================================================

dat <- read.csv("UKCovidWave1.csv", stringsAsFactors = FALSE)

# Convert categorical variables
dat$Region <- as.factor(dat$Region)
dat$RUCode <- as.factor(dat$RUCode)

# Format response variable
dat$Deaths <- as.numeric(dat$Deaths)
dat$Deaths[dat$Deaths == -1] <- NA

# Split into training and prediction datasets
train_dat <- subset(dat, !is.na(Deaths))
pred_dat  <- subset(dat,  is.na(Deaths))

# ==============================================================================
# Step 2: Age Variables Creation
# ==============================================================================

# Definitions:
# Young      = 0-24
# Middle     = 25-64
# Age65_74   = 65-74
# Age75_84   = 75-84
# Age85plus  = 85+

# ---------- Training Data ----------
train_dat$Pop_Young <- train_dat$Age0.4 + train_dat$Age5.7 + train_dat$Age8.9 +
  train_dat$Age10.14 + train_dat$Age15 + train_dat$Age16.17 +
  train_dat$Age18.19 + train_dat$Age20.24

train_dat$Pop_Middle <- train_dat$Age25.29 + train_dat$Age30.44 +
  train_dat$Age45.59 + train_dat$Age60.64

train_dat$prop_Young  <- safe_divide(train_dat$Pop_Young, train_dat$PopTot)
train_dat$prop_Middle <- safe_divide(train_dat$Pop_Middle, train_dat$PopTot)

train_dat$prop_Age65_74  <- safe_divide(train_dat$Age65.74, train_dat$PopTot)
train_dat$prop_Age75_84  <- safe_divide(train_dat$Age75.84, train_dat$PopTot)
train_dat$prop_Age85plus <- safe_divide(train_dat$Age85.89 + train_dat$Age90., train_dat$PopTot)

# ---------- Prediction Data ----------
pred_dat$Pop_Young <- pred_dat$Age0.4 + pred_dat$Age5.7 + pred_dat$Age8.9 +
  pred_dat$Age10.14 + pred_dat$Age15 + pred_dat$Age16.17 +
  pred_dat$Age18.19 + pred_dat$Age20.24

pred_dat$Pop_Middle <- pred_dat$Age25.29 + pred_dat$Age30.44 +
  pred_dat$Age45.59 + pred_dat$Age60.64

pred_dat$prop_Young  <- safe_divide(pred_dat$Pop_Young, pred_dat$PopTot)
pred_dat$prop_Middle <- safe_divide(pred_dat$Pop_Middle, pred_dat$PopTot)

pred_dat$prop_Age65_74  <- safe_divide(pred_dat$Age65.74, pred_dat$PopTot)
pred_dat$prop_Age75_84  <- safe_divide(pred_dat$Age75.84, pred_dat$PopTot)
pred_dat$prop_Age85plus <- safe_divide(pred_dat$Age85.89 + pred_dat$Age90., pred_dat$PopTot)

# ---------- Mortality Rate (EDA only, training data only) ----------
train_dat$Mortality_Rate   <- safe_divide(train_dat$Deaths, train_dat$PopTot)
train_dat$death_rate_1000  <- 1000 * safe_divide(train_dat$Deaths, train_dat$PopTot)

# ==============================================================================
# Step 3: Thematic Principal Component Analysis (PCA)
# ==============================================================================

# ---------------------------------------------------------
# Theme 1: Socioeconomic and Health Deprivation Index
# ---------------------------------------------------------
train_dat$prop_HHDepriv1 <- safe_divide(train_dat$HHDepriv1, train_dat$HH)
train_dat$prop_HHDepriv2 <- safe_divide(train_dat$HHDepriv2, train_dat$HH)
train_dat$prop_HHDepriv3 <- safe_divide(train_dat$HHDepriv3, train_dat$HH)
train_dat$prop_HHDepriv4 <- safe_divide(train_dat$HHDepriv4, train_dat$HH)
train_dat$prop_HHHealth  <- safe_divide(train_dat$HH_HealthPrb, train_dat$HH)
train_dat$prop_GradeDE   <- safe_divide(train_dat$GradeDE, train_dat$PopTot)
train_dat$prop_NoQual    <- safe_divide(train_dat$NoQual, train_dat$PopTot)

pred_dat$prop_HHDepriv1 <- safe_divide(pred_dat$HHDepriv1, pred_dat$HH)
pred_dat$prop_HHDepriv2 <- safe_divide(pred_dat$HHDepriv2, pred_dat$HH)
pred_dat$prop_HHDepriv3 <- safe_divide(pred_dat$HHDepriv3, pred_dat$HH)
pred_dat$prop_HHDepriv4 <- safe_divide(pred_dat$HHDepriv4, pred_dat$HH)
pred_dat$prop_HHHealth  <- safe_divide(pred_dat$HH_HealthPrb, pred_dat$HH)
pred_dat$prop_GradeDE   <- safe_divide(pred_dat$GradeDE, pred_dat$PopTot)
pred_dat$prop_NoQual    <- safe_divide(pred_dat$NoQual, pred_dat$PopTot)

vars_depriv <- c("prop_HHDepriv1", "prop_HHDepriv2", "prop_HHDepriv3",
                 "prop_HHDepriv4", "prop_HHHealth", "prop_GradeDE", "prop_NoQual")

res_depriv <- apply_pca_to_train_pred(train_dat, pred_dat, vars_depriv, "Deprivation_Index")
train_dat <- res_depriv$train_df
pred_dat  <- res_depriv$pred_df
pca_depriv <- res_depriv$pca_fit

# ---------------------------------------------------------
# Theme 2: Housing Crowding and Environment Index
# ---------------------------------------------------------
train_dat$prop_HH1Pers <- safe_divide(train_dat$HH_1Pers, train_dat$HH)
train_dat$prop_HHNoCH  <- safe_divide(train_dat$HHNoCH, train_dat$HH)
train_dat$prop_Shared2 <- safe_divide(train_dat$DwellShared2, train_dat$Dwell)
train_dat$prop_Shared3 <- safe_divide(train_dat$DwellShared3., train_dat$Dwell)

pred_dat$prop_HH1Pers <- safe_divide(pred_dat$HH_1Pers, pred_dat$HH)
pred_dat$prop_HHNoCH  <- safe_divide(pred_dat$HHNoCH, pred_dat$HH)
pred_dat$prop_Shared2 <- safe_divide(pred_dat$DwellShared2, pred_dat$Dwell)
pred_dat$prop_Shared3 <- safe_divide(pred_dat$DwellShared3., pred_dat$Dwell)

vars_crowding <- c("PopDens", "prop_HH1Pers", "prop_HHNoCH", "prop_Shared2", "prop_Shared3")

res_crowding <- apply_pca_to_train_pred(train_dat, pred_dat, vars_crowding, "Crowding_Index")
train_dat <- res_crowding$train_df
pred_dat  <- res_crowding$pred_df
pca_crowding <- res_crowding$pca_fit

# ---------------------------------------------------------
# Theme 3: Ethnic Diversity and Mobility Index
# ---------------------------------------------------------
train_dat$prop_EthMixed  <- safe_divide(train_dat$EthMixed, train_dat$PopTot)
train_dat$prop_EthAsian  <- safe_divide(train_dat$EthAsian, train_dat$PopTot)
train_dat$prop_EthBlack  <- safe_divide(train_dat$EthBlack, train_dat$PopTot)
train_dat$prop_EthOther  <- safe_divide(train_dat$EthOther, train_dat$PopTot)
train_dat$prop_BornNonEU <- safe_divide(train_dat$BornNonEU, train_dat$PopTot)
train_dat$prop_NoUKLang  <- safe_divide(train_dat$HHNoUKLang, train_dat$HH)

pred_dat$prop_EthMixed  <- safe_divide(pred_dat$EthMixed, pred_dat$PopTot)
pred_dat$prop_EthAsian  <- safe_divide(pred_dat$EthAsian, pred_dat$PopTot)
pred_dat$prop_EthBlack  <- safe_divide(pred_dat$EthBlack, pred_dat$PopTot)
pred_dat$prop_EthOther  <- safe_divide(pred_dat$EthOther, pred_dat$PopTot)
pred_dat$prop_BornNonEU <- safe_divide(pred_dat$BornNonEU, pred_dat$PopTot)
pred_dat$prop_NoUKLang  <- safe_divide(pred_dat$HHNoUKLang, pred_dat$HH)

vars_diversity <- c("prop_EthMixed", "prop_EthAsian", "prop_EthBlack",
                    "prop_EthOther", "prop_BornNonEU", "prop_NoUKLang")

res_diversity <- apply_pca_to_train_pred(train_dat, pred_dat, vars_diversity, "Diversity_Index")
train_dat <- res_diversity$train_df
pred_dat  <- res_diversity$pred_df
pca_diversity <- res_diversity$pca_fit

# ---------------------------------------------------------
# Theme 4: Public Transport Exposure Index
# ---------------------------------------------------------
train_dat$prop_Metro <- safe_divide(train_dat$MetroUsers, train_dat$PopTot)
train_dat$prop_Train <- safe_divide(train_dat$TrainUsers, train_dat$PopTot)
train_dat$prop_Bus   <- safe_divide(train_dat$BusUsers, train_dat$PopTot)

pred_dat$prop_Metro <- safe_divide(pred_dat$MetroUsers, pred_dat$PopTot)
pred_dat$prop_Train <- safe_divide(pred_dat$TrainUsers, pred_dat$PopTot)
pred_dat$prop_Bus   <- safe_divide(pred_dat$BusUsers, pred_dat$PopTot)

vars_transit <- c("prop_Metro", "prop_Train", "prop_Bus")

res_transit <- apply_pca_to_train_pred(train_dat, pred_dat, vars_transit, "Transit_Index")
train_dat <- res_transit$train_df
pred_dat  <- res_transit$pred_df
pca_transit <- res_transit$pca_fit

# ==============================================================================
# Step 4: RUCode Clustering
# ==============================================================================

# Cluster based on the mean of structural variables
ru_mean <- aggregate(
  cbind(prop_Young, prop_Middle, prop_Age65_74, prop_Age75_84, prop_Age85plus,
        Deprivation_Index, Crowding_Index, Diversity_Index, Transit_Index) ~ RUCode,
  data = train_dat,
  FUN = mean
)

rownames(ru_mean) <- ru_mean$RUCode
ru_cluster_data <- scale(ru_mean[, -1, drop = FALSE])

ru_hc <- hclust(dist(ru_cluster_data), method = "ward.D2")

# Cut the dendrogram into 4 distinct clusters
ru_group_map <- data.frame(
  RUCode = names(cutree(ru_hc, k = 4)),
  RU_Cluster = cutree(ru_hc, k = 4)
)

ru_group_map$RU_Cluster <- factor(ru_group_map$RU_Cluster)

train_dat <- merge(train_dat, ru_group_map, by = "RUCode", all.x = TRUE, sort = FALSE)
pred_dat  <- merge(pred_dat,  ru_group_map, by = "RUCode", all.x = TRUE, sort = FALSE)

# Restore original sorting by ID
train_dat <- train_dat[order(train_dat$ID), ]
pred_dat  <- pred_dat[order(pred_dat$ID), ]

# ==============================================================================
# Step 5: EDA & Assumption Checks
# ==============================================================================

library(ggplot2)

# Proportion of care home residents
train_dat$prop_LACare     <- safe_divide(train_dat$LACare, train_dat$PopTot)
train_dat$prop_PrivNurs   <- safe_divide(train_dat$PrivCareNurs, train_dat$PopTot)
train_dat$prop_PrivNoNurs <- safe_divide(train_dat$PrivCareNoNurs, train_dat$PopTot)

pred_dat$prop_LACare     <- safe_divide(pred_dat$LACare, pred_dat$PopTot)
pred_dat$prop_PrivNurs   <- safe_divide(pred_dat$PrivCareNurs, pred_dat$PopTot)
pred_dat$prop_PrivNoNurs <- safe_divide(pred_dat$PrivCareNoNurs, pred_dat$PopTot)

age_df <- rbind(
  data.frame(Value = train_dat$prop_Young,
             Mortality_Rate = train_dat$Mortality_Rate,
             AgeGroup = "Young"),
  data.frame(Value = train_dat$prop_Age65_74,
             Mortality_Rate = train_dat$Mortality_Rate,
             AgeGroup = "Age65_74"),
  data.frame(Value = train_dat$prop_Age75_84,
             Mortality_Rate = train_dat$Mortality_Rate,
             AgeGroup = "Age75_84"),
  data.frame(Value = train_dat$prop_Age85plus,
             Mortality_Rate = train_dat$Mortality_Rate,
             AgeGroup = "Age85plus")
)

care_df <- rbind(
  data.frame(Value = train_dat$prop_LACare,
             Mortality_Rate = train_dat$Mortality_Rate,
             CareType = "LACare"),
  data.frame(Value = train_dat$prop_PrivNurs,
             Mortality_Rate = train_dat$Mortality_Rate,
             CareType = "PrivNurs"),
  data.frame(Value = train_dat$prop_PrivNoNurs,
             Mortality_Rate = train_dat$Mortality_Rate,
             CareType = "PrivNoNurs")
)

print(
  ggplot(age_df, aes(x = Value, y = Mortality_Rate)) +
    geom_point(alpha = 0.2) +
    geom_smooth(se = FALSE, color = "red") +
    facet_wrap(~AgeGroup, scales = "free_x") +
    labs(title = "Mortality vs Age Structure",
         x = "Proportion", y = "Mortality rate") +
    theme_minimal()
)

print(
  ggplot(care_df, aes(x = Value, y = Mortality_Rate)) +
    geom_point(alpha = 0.2) +
    geom_smooth(se = FALSE, color = "red") +
    facet_wrap(~CareType, scales = "free_x") +
    labs(title = "Mortality vs Care-home Variables",
         x = "Proportion", y = "Mortality rate") +
    theme_minimal()
)

# ==============================================================================
# Model Building
# ==============================================================================

# ---------------------------------------------------------
#set a LM baseline as a standard model
# ---------------------------------------------------------

lm1 <- lm(
  Deaths ~ Region + prop_Young + prop_Age65_74 + prop_Age75_84 + prop_Age85plus + prop_LACare + prop_PrivNurs + prop_PrivNoNurs +
    Deprivation_Index + Crowding_Index + Diversity_Index + Transit_Index,
  data = train_dat
)

summary(lm1)

##Draw the diagnostics of LM to determine whether it is good##

par(mfrow = c(2, 2))
plot(lm1)

# ---------------------------------------------------------
#Poisson GLM with offset
# ---------------------------------------------------------

glm_pois1 <- glm(
  Deaths ~ Region + prop_Young + prop_Age65_74 + prop_Age75_84 + prop_Age85plus + prop_LACare + prop_PrivNurs + prop_PrivNoNurs +
    Deprivation_Index + Crowding_Index + Diversity_Index + Transit_Index +
    offset(log(PopTot)),
  family = poisson(link = "log"),
  data = train_dat
)

summary(glm_pois1)
deviance(glm_pois1) / df.residual(glm_pois1)

# ---------------------------------------------------------
#quasi-Poisson
# ---------------------------------------------------------

glm_qp1 <- glm(
  Deaths ~ Region + prop_Young + prop_Age65_74 + prop_Age75_84 + prop_Age85plus + prop_LACare + prop_PrivNurs + prop_PrivNoNurs +
    Deprivation_Index + Crowding_Index + Diversity_Index + Transit_Index +
    offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat
)

summary(glm_qp1)
summary(glm_qp1)$dispersion

###diagnostics###
par(mfrow = c(1, 2))

plot(
  fitted(glm_qp1),
  residuals(glm_qp1, type = "deviance"),
  xlab = "Fitted values",
  ylab = "Deviance residuals",
  main = "Deviance Residuals vs Fitted",
  pch = 16, cex = 0.5
)
abline(h = 0, col = 2)

plot(
  fitted(glm_qp1),
  residuals(glm_qp1, type = "pearson"),
  xlab = "Fitted values",
  ylab = "Pearson residuals",
  main = "Pearson Residuals vs Fitted",
  pch = 16, cex = 0.5
)
abline(h = 0, col = 2)

# ---------------------------------------------------------
#Try to add RU cluster
# ---------------------------------------------------------

glm_qp_ru <- glm(
  Deaths ~ Region + prop_Young + prop_Age65_74 + prop_Age75_84 + prop_Age85plus + prop_LACare + prop_PrivNurs + prop_PrivNoNurs +
    Deprivation_Index + Crowding_Index + Diversity_Index + Transit_Index +
    RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat
)

summary(glm_qp_ru)
summary(glm_qp_ru)$dispersion
explained_dev <- 1 - deviance(glm_qp_ru) / glm_qp_ru$null.deviance
explained_dev 

####delete prop_Age65_74
glm_qp_ru_1 <- glm(
  Deaths ~ Region + prop_Young + prop_Age75_84 + prop_Age85plus + prop_LACare + prop_PrivNurs + prop_PrivNoNurs +
    Deprivation_Index + Crowding_Index + Diversity_Index + Transit_Index +
    RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat
)

# ---------------------------------------------------------
#delete Transit_Index
# ---------------------------------------------------------
glm_qp_ru2 <- glm(
  Deaths ~ Region + prop_Young + prop_Age75_84 + prop_Age85plus + prop_LACare + prop_PrivNurs + prop_PrivNoNurs +
    Deprivation_Index + Crowding_Index + Diversity_Index +
    RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat
)

summary(glm_qp_ru2)
summary(glm_qp_ru2)$dispersion
explained_dev_2 <- 1 - deviance(glm_qp_ru2) / glm_qp_ru2$null.deviance
explained_dev_2 
anova(glm_qp_ru2, glm_qp_ru_1, test = "F") 

# ---------------------------------------------------------
#Try to delete Diversity_Index
# ---------------------------------------------------------

glm_qp_ru3 <- glm(
  Deaths ~ Region + prop_Young + prop_Age65_74 + prop_Age75_84 + prop_Age85plus + prop_LACare + prop_PrivNurs + prop_PrivNoNurs +
    Deprivation_Index + Crowding_Index +
    RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat
)

summary(glm_qp_ru3)
summary(glm_qp_ru3)$dispersion
explained_dev_3 <- 1 - deviance(glm_qp_ru3) / glm_qp_ru3$null.deviance
explained_dev_3

###Go back to glm_qp_ru2###

#####take a look at the residuals####
par(mfrow = c(1, 2))

plot(
  fitted(glm_qp_ru2),
  residuals(glm_qp_ru2, type = "deviance"),
  xlab = "Fitted values",
  ylab = "Deviance residuals",
  main = "Deviance Residuals vs Fitted",
  pch = 16, cex = 0.5
)
abline(h = 0, col = 2)

plot(
  fitted(glm_qp_ru2),
  residuals(glm_qp_ru2, type = "pearson"),
  xlab = "Fitted values",
  ylab = "Pearson residuals",
  main = "Pearson Residuals vs Fitted",
  pch = 16, cex = 0.5
)
abline(h = 0, col = 2)

# ---------------------------------------------------------
#Consider about gam model,based on glm2
# ---------------------------------------------------------
library(mgcv)

gam_qp_ru2 <- gam(
  Deaths ~ 
    Region + s(prop_Young) + s(prop_Age75_84) + s(prop_Age85plus) + s(prop_LACare) + s(prop_PrivNurs) + s(prop_PrivNoNurs) + s(Deprivation_Index) +
    s(Crowding_Index) + s(Diversity_Index) + RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat,
  method = "REML"
)
summary(gam_qp_ru2)
plot(gam_qp_ru2, pages = 1, shade = TRUE)
gam.check(gam_qp_ru2)

# ---------------------------------------------------------
# now consider gam while Deprivation_Index remains glm
# ---------------------------------------------------------
gam_final <- gam(
  Deaths ~ 
    Region + s(prop_Young) + s(prop_Age75_84) + s(prop_Age85plus) + s(prop_LACare) + s(prop_PrivNurs) + 
    s(prop_PrivNoNurs) + Deprivation_Index + s(Crowding_Index) + s(Diversity_Index) + RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat,
  method = "REML"
)
summary(gam_final) ##29.4%
plot(gam_final, pages = 1, shade = TRUE)
gam.check(gam_final)

# ---------------------------------------------------------
#gam_int_1
# ---------------------------------------------------------
gam_int_1 <- gam(
  Deaths ~
    Region + s(prop_Young) + s(prop_Age65_74) + s(prop_Age75_84) + s(prop_Age85plus) + s(prop_LACare) + s(prop_PrivNurs) + s(prop_PrivNoNurs) +
    Deprivation_Index + s(Crowding_Index) + s(Crowding_Index, by = RU_Cluster) + s(Diversity_Index) +
    RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat,
  method = "REML"
)

summary(gam_int_1)
anova(gam_qp_ru2, gam_int_1, test = "F")
plot(gam_int_1, pages = 1, shade = TRUE)
gam.check(gam_int_1)

# ---------------------------------------------------------
#gam_int_2
# ---------------------------------------------------------

gam_int_2 <- gam(
  Deaths ~
    Region + s(prop_Young) + s(prop_Age65_74) + s(prop_Age75_84) + s(prop_Age85plus) +
    s(prop_LACare) + s(prop_PrivNurs) + s(prop_PrivNoNurs) +
    Deprivation_Index + s(Crowding_Index) + s(Diversity_Index, by = RU_Cluster) + s(Diversity_Index) +
    RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat,
  method = "REML"
)
summary(gam_int_2)
anova(gam_qp_ru2, gam_int_2, test = "F")
plot(gam_int_2, pages = 1, shade = TRUE)
gam.check(gam_int_2)

# ---------------------------------------------------------
#gam_int_3
# ---------------------------------------------------------

# First test the most substantively plausible interaction: prop_Age85plus and Region.
# During the first wave, the mortality implications of a larger 85+ population may have differed across regions.
gam_int_3 <- gam(
  Deaths ~
    Region +s(prop_Young) + s(prop_Age65_74) + s(prop_Age75_84) + s(prop_Age85plus) +s(prop_Age85plus, by = Region) +  s(prop_LACare) + s(prop_PrivNurs) + s(prop_PrivNoNurs) +
    Deprivation_Index + s(Crowding_Index) + s(Diversity_Index) +
    RU_Cluster + offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat,
  method = "REML"
)
summary(gam_int_3) 


# ---------------------------------------------------------
#gam_int_4
# ---------------------------------------------------------
# Interaction 4: Private nursing home effect varies by Region
gam_int_4 <- gam(
  Deaths ~ 
    Region +
    s(prop_Young) +
    s(prop_Age75_84) +
    s(prop_Age85plus) +
    s(prop_LACare) +
    s(prop_PrivNurs, by = Region) +
    s(prop_PrivNoNurs) +
    Deprivation_Index +
    s(Crowding_Index) +
    s(Diversity_Index) +
    RU_Cluster +
    offset(log(PopTot)),
  family = quasipoisson(link = "log"),
  data = train_dat,
  method = "REML"
)

summary(gam_int_4)
gam.check(gam_int_4)

par(mfrow = c(1, 2))
fit <- fitted(gam_final)
res_dev <- residuals(gam_final, type = "deviance")

qqnorm(res_dev, main = "Q-Q Plot of Deviance Residuals")
qqline(res_dev, lty = 2)

plot(fit, res_dev,
     xlab = "Fitted values",
     ylab = "Deviance residuals",
     main = "Residuals vs Fitted")
abline(h = 0, lty = 2)



# ==============================================================================
# Prediction
# ==============================================================================

pred_mu <- predict(gam_final, newdata = pred_dat, type = "response", se.fit = TRUE)

# calculate phi 
phi_hat <- summary(gam_final)$dispersion
var_Yi    <- phi_hat * pred_mu$fit
var_muhat <- pred_mu$se.fit^2
sigma_i   <- sqrt(var_Yi + var_muhat)

pred_out <- data.frame(
  ID    = pred_dat$ID,
  Pred  = pred_mu$fit,
  SD    = sigma_i
)
write.table(pred_out, "ICA2_Group99_pred.dat", row.names = FALSE, col.names = FALSE,quote = FALSE)

# ==============================================================================
# Figure
# ==============================================================================

par(
  mfrow = c(1, 2),
  mar = c(4, 4, 2.2, 1),
  oma = c(0, 0, 0, 0)
)

# ========================
# Distribution
# ========================

hist(
  train_dat$Deaths,
  breaks = 30,
  col = "skyblue",
  border = "white",
  main = "Distribution of Deaths",
  xlab = "Deaths",
  ylab = "Count",
  cex.main = 0.8,
  cex.lab = 0.7,
  cex.axis = 0.65
)

plot(
  log(train_dat$PopTot),
  train_dat$Deaths,
  pch = 16,
  cex = 0.25,
  col = rgb(0, 0, 1, 0.25),
  main = "Deaths vs log(PopTot)",
  xlab = "log(PopTot)",
  ylab = "Deaths",
  cex.main = 0.8,
  cex.lab = 0.7,
  cex.axis = 0.65
)

lines(
  lowess(log(train_dat$PopTot), train_dat$Deaths),
  col = "red",
  lwd = 1.3
)

par(mfrow = c(1, 1))

par(mfrow = c(1,3))
# =========================
# Region
# =========================
boxplot(Deaths ~ Region, data = train_dat,
        col = "lightpink",
        las = 2,
        main = "Deaths by Region",
        ylab = "Deaths",
        cex.main = 0.8,
        cex.lab = 0.7,
        cex.axis = 0.6)

# =========================
# RU
# =========================
boxplot(Mortality_Rate ~ RU_Cluster, data = train_dat,
        col = "lightgreen",
        main = "Mortality by RU Cluster",
        xlab = "RU Cluster",
        ylab = "Mortality rate",
        cex.main = 0.8,
        cex.lab = 0.7,
        cex.axis = 0.6)

# =========================
# Interaction (2)
# =========================
boxplot(prop_Age85plus ~ Region, data = train_dat,
        col = "lightblue",
        las = 2,
        main = "Age 85+ by Region",
        ylab = "Proportion 85+",
        cex.main = 0.8,
        cex.lab = 0.7,
        cex.axis = 0.6)

par(mfrow = c(1,1))

# =========================
#  Care
# =========================
par(mfrow = c(1, 3), mar = c(4.5, 4, 2, 1))

# Care
care_vars <- c("prop_LACare", "prop_PrivNurs", "prop_PrivNoNurs")

for (v in care_vars) {
  plot(train_dat[[v]], train_dat$Mortality_Rate,
       pch = 16, cex = 0.25, col = rgb(0, 0, 0, 0.25),
       xlab = v, ylab = "Mortality rate",
       main = v,
       cex.main = 0.8,
       cex.lab = 0.7,
       cex.axis = 0.6)
  lines(lowess(train_dat[[v]], train_dat$Mortality_Rate), col = "red", lwd = 1.2)
}

# Correlation heatmap using the variables already grouped in preprocessing
cor_groups <- list(
  Mortality = c("death_rate_1000"),
  Age = c("prop_Young", "prop_Middle", "prop_Age65_74", "prop_Age75_84", "prop_Age85plus"),
  Care = c("prop_LACare", "prop_PrivNurs", "prop_PrivNoNurs"),
  PCA_Index = c("Deprivation_Index", "Crowding_Index", "Diversity_Index", "Transit_Index")
)

cor_vars <- unlist(cor_groups, use.names = FALSE)
cor_vars <- cor_vars[cor_vars %in% names(train_dat)]

cor_data <- train_dat[, cor_vars, drop = FALSE]
cor_data <- cor_data[, sapply(cor_data, function(x) is.numeric(x) && sum(!is.na(x)) > 2 && sd(x, na.rm = TRUE) > 0), drop = FALSE]

cor_mat <- cor(cor_data, use = "pairwise.complete.obs")

# Keep the thematic ordering defined above
cor_long <- as.data.frame(as.table(cor_mat))
names(cor_long) <- c("Variable1", "Variable2", "Correlation")

# Lower triangle only, to avoid duplicated information
cor_long$Var1_num <- match(cor_long$Variable1, colnames(cor_mat))
cor_long$Var2_num <- match(cor_long$Variable2, colnames(cor_mat))
cor_long <- cor_long[cor_long$Var1_num >= cor_long$Var2_num, ]

ggplot(cor_long, aes(x = Variable1, y = Variable2, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.2) +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = 0, limits = c(-1, 1), name = "Correlation"
  ) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.x = element_text(angle = 55, hjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    panel.grid = element_blank(),
    legend.position = "right"
  )

# =========================
# Diagnostics
# =========================
par(
  mfrow = c(1, 2),
  mar = c(4, 4, 2.2, 1),
  oma = c(0, 0, 0, 0)
)

fit <- fitted(gam_final)
res_dev <- residuals(gam_final, type = "deviance")

qqnorm(
  res_dev,
  main = "Q-Q Plot of Deviance Residuals",
  xlab = "Theoretical quantiles",
  ylab = "Sample quantiles",
  pch = 1,
  cex = 0.45,
  cex.main = 0.8,
  cex.lab = 0.75,
  cex.axis = 0.65
)
qqline(res_dev, lty = 1, lwd = 1)

plot(
  fit, res_dev,
  xlab = "Fitted values",
  ylab = "Deviance residuals",
  main = "Residuals vs Fitted",
  pch = 1,
  cex = 0.45,
  cex.main = 0.8,
  cex.lab = 0.75,
  cex.axis = 0.65
)
abline(h = 0, lty = 1, lwd = 1)

par(mfrow = c(1,1))


model_comp <- data.frame(
  Model = c(
    "LM baseline",
    "Poisson GLM",
    "Quasi-Poisson GLM",
    "Simplified Quasi-Poisson",
    "Final Quasi-Poisson GAM"
  ),
  `Key change` = c(
    "Linear baseline",
    "Count model + offset(log(PopTot))",
    "Allows overdispersion",
    "Simplified variables",
    "Added smooth terms in GAM"
  ),
  `Fit evidence` = c(
    "R-squared = 0.231",
    "Residual deviance/df = 2.79",
    "Dispersion = 2.96",
    "Explained deviance ~ 26.2%",
    "Explained deviance ~ 29.4%"
  ),
  Decision = c(
    "Baseline only",
    "Overdispersion detected",
    "More suitable than Poisson",
    "Used for simplification",
    "Final model chosen"
  ),
  check.names = FALSE
)

knitr::kable(
  model_comp,
  caption = "Summary of candidate models used in model building",
  align = c("l", "l", "l", "l")
)

# ==============================================================================
# Step 6: Automatic Plot Generation and Saving
# ==============================================================================

# 1. Distribution and Population Analysis
pdf("Figure1_Distribution_and_Pop.pdf", width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(4, 4, 2.2, 1))
hist(train_dat$Deaths, breaks = 30, col = "skyblue", border = "white",
     main = "Distribution of Deaths", xlab = "Deaths")
plot(log(train_dat$PopTot), train_dat$Deaths, pch = 16, cex = 0.25, 
     col = rgb(0, 0, 1, 0.25), main = "Deaths vs log(PopTot)", xlab = "log(PopTot)")
lines(lowess(log(train_dat$PopTot), train_dat$Deaths), col = "red", lwd = 1.3)
dev.off()

# 2. Regional and Cluster Analysis
pdf("Figure2_Region_and_Clusters.pdf", width = 12, height = 5)
par(mfrow = c(1, 3), mar = c(6, 4, 2.2, 1))
boxplot(Deaths ~ Region, data = train_dat, col = "lightpink", las = 2,
        main = "Deaths by Region", ylab = "Deaths")
boxplot(Mortality_Rate ~ RU_Cluster, data = train_dat, col = "lightgreen",
        main = "Mortality by RU Cluster", xlab = "RU Cluster")
boxplot(prop_Age85plus ~ Region, data = train_dat, col = "lightblue", las = 2,
        main = "Age 85+ by Region", ylab = "Proportion 85+")
dev.off()

# 3. Care Home Variables vs Mortality
pdf("Figure3_Care_Home_Analysis.pdf", width = 12, height = 4)
par(mfrow = c(1, 3), mar = c(4.5, 4, 2, 1))
care_vars <- c("prop_LACare", "prop_PrivNurs", "prop_PrivNoNurs")
for (v in care_vars) {
  plot(train_dat[[v]], train_dat$Mortality_Rate, pch = 16, cex = 0.25, 
       col = rgb(0, 0, 0, 0.25), xlab = v, ylab = "Mortality rate", main = v)
  lines(lowess(train_dat[[v]], train_dat$Mortality_Rate), col = "red", lwd = 1.2)
}
dev.off()

# 4. Correlation Heatmap (using ggplot2)
p_cor <- ggplot(cor_long, aes(x = Variable1, y = Variable2, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.2) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       midpoint = 0, limits = c(-1, 1), name = "Correlation") +
  coord_fixed() + labs(x = NULL, y = NULL, title = "Variable Correlation Heatmap") +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 7))

ggsave("Figure4_Correlation_Heatmap.png", plot = p_cor, width = 8, height = 7, dpi = 300)

# 5. Final Model Diagnostics
pdf("Figure5_Model_Diagnostics.pdf", width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(4, 4, 2.2, 1))
fit_vals <- fitted(gam_final)
res_dev <- residuals(gam_final, type = "deviance")
qqnorm(res_dev, main = "Q-Q Plot of Deviance Residuals", cex = 0.45)
qqline(res_dev, lty = 1, lwd = 1)
plot(fit_vals, res_dev, xlab = "Fitted values", ylab = "Deviance residuals",
     main = "Residuals vs Fitted", pch = 1, cex = 0.45)
abline(h = 0, lty = 1, lwd = 1)
dev.off()

# 6. GAM Smooth Terms
pdf("Figure6_GAM_Smooth_Effects.pdf", width = 10, height = 8)
plot(gam_final, pages = 1, shade = TRUE, main = "Smooth Effects of GAM")
dev.off()

# ==============================================================================
# End of Script
# ==============================================================================
