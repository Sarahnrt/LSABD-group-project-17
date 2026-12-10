# block 1 : packages and settings

library(tidyverse)
library(ggrepel)

alpha   <- 0.05
protein <- "CXCL17"

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# block 2 : load data 

olink     <- readRDS("data/olink_clean.rds")
meta_base <- olink$meta_base
npx_base  <- olink$npx_base

if ("sample_kit_id" %in% names(npx_base)) {
  stopifnot(identical(as.character(npx_base$sample_kit_id),
                      as.character(meta_base$sample_kit_id)))
  npx_mat <- as.matrix(dplyr::select(npx_base, -sample_kit_id))
} else {
  npx_mat <- as.matrix(npx_base)
}
rownames(npx_mat) <- meta_base$sample_kit_id
stopifnot(protein %in% colnames(npx_mat), !anyNA(npx_mat))

# block 3 : create analysis table 

dat <- tibble(
  sample = meta_base$sample_kit_id,
  npx    = as.numeric(npx_mat[, protein]),
  age    = relevel(factor(meta_base$subject.ageGroup), ref = "Young Adult"),
  sex    = relevel(factor(meta_base$subject.biologicalSex), ref = "Female"),
  batch  = droplevels(factor(meta_base$olink_batch_id)),
  cmv    = relevel(factor(meta_base$cmv_status), ref = "Negative")
)
glimpse(dat)

# block 4 : Is the question testable?

colSums(is.na(dat))                 # geen ontbrekende waarden verwacht
dat %>% count(age, sex)             # mensen per leeftijd x geslacht
table(dat$age, dat$sex, dat$batch)

dat %>%
  group_by(age, sex) %>%
  summarise(n = n(), mean = mean(npx), sd = sd(npx), .groups = "drop")

ggplot(dat, aes(npx)) +
  geom_histogram(bins = 20, fill = "grey60", colour = "white") +
  labs(x = paste(protein, "(NPX, log2)"), y = "Number of people") +
  theme_classic(base_size = 12)

# block 5 : models 

fit_crude <- lm(npx ~ age, data = dat)
fit_adj   <- lm(npx ~ age + sex + batch, data = dat)

summary(fit_adj)
confint(fit_adj)

#block 6 : test hypothesis (age coefficient = 0)

a_name <- "ageOlder Adult"

b_age  <- unname(coef(fit_adj)[a_name])
ci_age <- confint(fit_adj)[a_name, ]
p_age  <- summary(fit_adj)$coefficients[a_name, "Pr(>|t|)"]

drop1(fit_adj, scope = ~ age, test = "F")

ss <- drop1(fit_adj, scope = ~ age)
partial_r2 <- ss$`Sum of Sq`[2] / (ss$`Sum of Sq`[2] + ss$RSS[1])

c(estimate = b_age, lower = ci_age[1], upper = ci_age[2],
  fold_change = 2^b_age, p = p_age, partial_R2 = partial_r2)

# block 7 : unadjusted versus adjusted

cmp <- tibble(
  model    = c("Crude (age only)", "Adjusted (age + sex + batch)"),
  estimate = c(coef(fit_crude)[a_name], coef(fit_adj)[a_name]),
  lower    = c(confint(fit_crude)[a_name, 1], confint(fit_adj)[a_name, 1]),
  upper    = c(confint(fit_crude)[a_name, 2], confint(fit_adj)[a_name, 2])
) %>% mutate(fold_change = 2^estimate)
cmp
write_csv(cmp, "results/02_age_effect_crude_vs_adjusted.csv")

# block 8 : Is the effect of age the same for both sexes? (interaction)

fit_int <- lm(npx ~ age * sex + batch, data = dat)
anova(fit_adj, fit_int)

p_int  <- anova(fit_adj, fit_int)$`Pr(>F)`[2]
i_name <- "ageOlder Adult:sexMale"
b_int  <- unname(coef(fit_int)[i_name])
ci_int <- confint(fit_int)[i_name, ]
c(interaction = b_int, lower = ci_int[1], upper = ci_int[2], p = p_int)

# block 9 : sensitivity test using CMV

fit_cmv <- lm(npx ~ age + sex + cmv + batch, data = dat)
cbind(estimate = coef(fit_cmv), confint(fit_cmv))[a_name, ]

# block 10 : check assumptions

par(mfrow = c(2, 2))
plot(fit_adj)
par(mfrow = c(1, 1))

shapiro.test(residuals(fit_adj))
which(cooks.distance(fit_adj) > 4 / nrow(dat))

# block 11 : bootstrap van het leeftijdseffect

set.seed(2026)
boot_age <- replicate(2000, {
  idx <- sample(nrow(dat), replace = TRUE)
  coef(lm(npx ~ age + sex + batch, data = dat[idx, ]))[a_name]
})
ci_boot <- quantile(boot_age, c(0.025, 0.975), na.rm = TRUE)
ci_boot

# block 12 : boxplot per age group 

p_data <- ggplot(dat, aes(x = age, y = npx)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90", width = 0.5) +
  geom_jitter(aes(colour = sex, shape = batch), width = 0.15, size = 2.2, alpha = 0.85) +
  scale_colour_manual(values = c(Female = "#CC79A7", Male = "#0072B2")) +
  labs(x = NULL, y = paste(protein, "(NPX, log2)"), colour = "Sex", shape = "Olink batch",
       title = paste(protein, "by age group"),
       subtitle = "Each dot is one person (baseline sample); values are not batch-corrected") +
  theme_classic(base_size = 12)
p_data
ggsave("figures/02_cxcl17_age_boxplot.png", p_data, width = 7.5, height = 5.5, dpi = 300)

# block 13 : effectplot - unadjusted versus adjusted

p_eff <- ggplot(cmp, aes(x = model, y = estimate, ymin = lower, ymax = upper)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(size = 0.8) +
  labs(x = NULL, y = paste("Age effect on", protein, "(log2 NPX, older - young)"),
       title = paste("Age effect on", protein, "before and after adjustment")) +
  theme_classic(base_size = 12)
p_eff
ggsave("figures/02_age_effect_crude_vs_adjusted.png", p_eff, width = 6, height = 4, dpi = 300)

# block 14 : most importanr numbers 

f2 <- function(x) formatC(x, digits = 2, format = "f")
cat("n =", nrow(dat), "\n",
    "Crude effect:", f2(cmp$estimate[1]), "\n",
    "Adjusted effect:", f2(b_age), "(95% CI", f2(ci_age[1]), "to", f2(ci_age[2]), ")",
    "fold change", f2(2^b_age), "p =", signif(p_age, 3), "partial R2 =", f2(partial_r2), "\n",
    "Bootstrap CI:", f2(ci_boot[1]), "to", f2(ci_boot[2]), "\n",
    "Interaction age x sex:", f2(b_int), "p =", signif(p_int, 3), "\n")