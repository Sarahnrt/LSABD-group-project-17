# block 1 : load packages and settings 

# install.packages(c("tidyverse", "ggrepel", "pheatmap", "BiocManager"))
# BiocManager::install("limma")
library(tidyverse)
library(limma)
library(ggrepel)
library(pheatmap)

alpha <- 0.05
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# block 2 : load data + outlining 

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
stopifnot(nrow(npx_mat) == nrow(meta_base), !anyNA(npx_mat))

expr <- t(npx_mat)   # eiwitten x samples
cat("Proteins:", nrow(expr), "| Samples:", ncol(expr), "\n")

#block 3 : set up variables 

dat <- tibble(
  sample = meta_base$sample_kit_id,
  age    = relevel(factor(meta_base$subject.ageGroup), ref = "Young Adult"),
  sex    = factor(meta_base$subject.biologicalSex),
  batch  = droplevels(factor(meta_base$olink_batch_id)),
  cmv    = factor(meta_base$cmv_status)
)
table(dat$age, dat$batch)
table(dat$age, dat$sex)

# block 4 : amount of tested proteins 

n_tested <- nrow(expr)
n_tested

#block 5 : limma-model 

design <- model.matrix(~ age + sex + batch, data = dat)
colnames(design)
stopifnot(qr(design)$rank == ncol(design))

fit <- lmFit(expr, design)
fit <- eBayes(fit)
age_coef <- "ageOlder Adult"

annot <- if (file.exists("data/protein_annotation.csv")) {
  read_csv("data/protein_annotation.csv", show_col_types = FALSE) %>%
    dplyr::select(protein, panel) %>% distinct(protein, .keep_all = TRUE)
} else NULL

res <- topTable(fit, coef = age_coef, number = Inf, sort.by = "P",
                adjust.method = "BH", confint = TRUE) %>%
  rownames_to_column("protein") %>%
  mutate(
    FC = 2^logFC,
    adj.P.Bonferroni = p.adjust(P.Value, method = "bonferroni"),
    adj.P.Holm       = p.adjust(P.Value, method = "holm"),
    significant = adj.P.Val < alpha,
    direction = case_when(significant & logFC > 0 ~ "Higher in older",
                          significant & logFC < 0 ~ "Lower in older",
                          TRUE ~ "Not significant")
  )
if (!is.null(annot)) res <- left_join(res, annot, by = "protein")

write_csv(res, "results/03_differential_abundance_older_vs_young.csv")
head(res, 15)

# block 6 : amount per correctionmethods

n_raw  <- sum(res$P.Value < alpha)
n_bh   <- sum(res$adj.P.Val < alpha)
n_holm <- sum(res$adj.P.Holm < alpha)
n_bonf <- sum(res$adj.P.Bonferroni < alpha)
n_up   <- sum(res$direction == "Higher in older")
n_down <- sum(res$direction == "Lower in older")
n_exp  <- alpha * n_tested

tibble(method = c("Raw p < 0.05", "BH FDR < 0.05", "Holm < 0.05", "Bonferroni < 0.05"),
       n_proteins = c(n_raw, n_bh, n_holm, n_bonf))

# block 7 : p-value histogram 

p_hist <- ggplot(res, aes(P.Value)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "grey60", colour = "white") +
  labs(x = "Raw p-value", y = "Number of proteins",
       title = "Distribution of raw p-values (older vs young)") +
  theme_classic(base_size = 12)
p_hist
ggsave("figures/03_pvalue_histogram.png", p_hist, width = 6, height = 4, dpi = 300)

# block 8 : model without batch 

fit_nb <- eBayes(lmFit(expr, model.matrix(~ age + sex, data = dat)))
res_nb <- topTable(fit_nb, coef = age_coef, number = Inf, adjust.method = "BH")
n_bh_nobatch <- sum(res_nb$adj.P.Val < alpha)

tibble(model = c("age + sex + batch (used)", "age + sex (batch ignored)"),
       n_significant_FDR = c(n_bh, n_bh_nobatch))

# block 9 : sensitivity analysis with CMV

design_cmv <- model.matrix(~ age + sex + batch + cmv, data = dat)
stopifnot(qr(design_cmv)$rank == ncol(design_cmv))
fit_cmv <- eBayes(lmFit(expr, design_cmv))
res_cmv <- topTable(fit_cmv, coef = age_coef, number = Inf, adjust.method = "BH")
n_bh_cmv <- sum(res_cmv$adj.P.Val < alpha)
overlap  <- length(intersect(rownames(res_cmv)[res_cmv$adj.P.Val < alpha],
                             res$protein[res$significant]))
c(significant_with_cmv = n_bh_cmv, overlap_with_main_model = overlap)

# block 10 : volcano plot 

lab <- res %>% filter(significant) %>% slice_min(P.Value, n = 15)

volcano <- ggplot(res, aes(x = logFC, y = -log10(adj.P.Val), colour = direction)) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40") +
  geom_text_repel(data = lab, aes(label = protein), size = 3, colour = "black",
                  max.overlaps = Inf, segment.size = 0.2) +
  scale_colour_manual(values = c("Higher in older" = "#B2182B",
                                 "Lower in older"  = "#2166AC",
                                 "Not significant" = "grey70")) +
  labs(x = "log2 fold change (older - young)",
       y = "-log10 FDR-adjusted p-value (BH)", colour = NULL,
       title = "Differential protein abundance: older vs young adults",
       subtitle = paste0(n_tested, " proteins tested; dashed line = FDR 0.05; adjusted for sex and batch")) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")
volcano
ggsave("figures/03_volcano.png", volcano, width = 7.5, height = 5.5, dpi = 300)

# block 11 : heatmap of top 30 

top_n    <- min(30, nrow(res))
top_prot <- res$protein[seq_len(top_n)]

expr_corr <- removeBatchEffect(expr, batch = dat$batch,
                               design = model.matrix(~ age + sex, data = dat))
z <- t(scale(t(expr_corr[top_prot, ])))
z[z >  3] <-  3
z[z < -3] <- -3

ord <- order(dat$age, dat$batch)
annotation_col <- data.frame(Age = dat$age, Batch = dat$batch, row.names = dat$sample)

pheatmap(z[, ord],
         annotation_col = annotation_col[ord, , drop = FALSE],
         cluster_cols = FALSE, cluster_rows = TRUE,
         show_colnames = FALSE, fontsize_row = 8,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         breaks = seq(-3, 3, length.out = 101),
         main = paste0("Top ", top_n, " proteins by p-value (batch-corrected, z-scored; figure only)"),
         filename = "figures/03_heatmap_top_proteins.png", width = 8, height = 8)


# block 12 : best proteins 

res %>% filter(significant) %>%
  dplyr::select(protein, any_of("panel"), logFC, FC, CI.L, CI.R, P.Value, adj.P.Val) %>%
  slice_head(n = 20)

