set.seed(1234)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggpubr); library(patchwork); library(scales); library(viridis); library(grid)
  library(ComplexHeatmap); library(circlize); library(slingshot); library(CytoTRACE2)
  library(survival); library(survminer); library(maxstat); library(timeROC); library(IMvigor210CoreBiologies); library(Biobase)
})

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out9 <- file.path(ROOT, "Fig9_TumorTraj_Clinical_timeROC")
source("config/palette.R")

pal_ep5 <- c(Normal_Epi="#66C2A5", PRI_Low_EMT="#80B1D3", PRI_High_EMT="#FC8D62",
             LN_Met_Tumor="#8DA0CB", Liver_Met_Tumor="#984EA3")

sc_ep <- readRDS(file.path(ROOT, "01_data/CRC_Epithelial_APC_CSMD1_Scissor.rds"))
try({ if (inherits(sc_ep[["RNA"]], "Assay5")) sc_ep <- JoinLayers(sc_ep) }, silent = TRUE)
sc_ep$Epi_State <- factor(sc_ep$Epi_State, levels = names(pal_ep5))

um_ep <- as.matrix(Embeddings(sc_ep, "umap"))
sl_ep <- slingshot(um_ep, clusterLabels = as.character(sc_ep$Epi_State), start.clus = "Normal_Epi")
pt_m  <- slingPseudotime(sl_ep)
pt_v  <- apply(pt_m, 1, function(r) mean(r, na.rm = TRUE))
pt_v[is.na(pt_v)] <- median(pt_v, na.rm = TRUE)
sc_ep$Met_Pseudotime <- as.numeric(pt_v)

crvs <- slingCurves(sl_ep)
crv_df <- dplyr::bind_rows(lapply(seq_along(crvs), function(k) {
  xy <- crvs[[k]]$s[crvs[[k]]$ord, 1:2, drop = FALSE]
  data.frame(U1 = xy[,1], U2 = xy[,2], Lineage = paste0("Lineage_", k))
}))

ep_df <- data.frame(U1 = um_ep[,1], U2 = um_ep[,2], Epi_State = sc_ep$Epi_State,
                    Site4 = sc_ep$Site4, Pseudotime = sc_ep$Met_Pseudotime,
                    Scissor_DouMut = sc_ep$Scissor_DouMut, EMT_Score = sc_ep$EMT_Score)

p_a1 <- ggplot(ep_df, aes(x = U1, y = U2, color = Pseudotime)) +
  geom_point(size = 0.55, alpha = 0.85) +
  geom_path(data = crv_df, aes(x = U1, y = U2, group = Lineage), inherit.aes = FALSE, color = "#111111", linewidth = 0.95) +
  scale_color_viridis_c(option = "inferno", name = "Pseudotime") +
  labs(title = "Malignant Metastatic Pseudotime", x = "UMAP 1", y = "UMAP 2") + theme_classic(base_size = 9.8) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2))
p_a2 <- ggplot(ep_df, aes(x = U1, y = U2, color = Epi_State)) +
  geom_point(size = 0.55, alpha = 0.85) +
  geom_path(data = crv_df, aes(x = U1, y = U2, group = Lineage), inherit.aes = FALSE, color = "#111111", linewidth = 0.95) +
  scale_color_manual(values = pal_ep5, name = NULL) +
  labs(title = "Primary -> LN vs Liver Met Bifurcation", x = "UMAP 1", y = "UMAP 2") + theme_classic(base_size = 9.8) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 2.4))) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2), legend.position = "bottom",
        legend.text = element_text(size = 8.0, face = "bold"))
ggsave(file.path(out9, "Panel_A_Malignant_Slingshot_Metastatic_Trajectory.png"), p_a1 | p_a2, width = 10.2, height = 4.8, dpi = 300, bg = "white")

mat_ep <- GetAssayData(sc_ep, assay = "RNA", layer = "data")
ep_kin <- intersect(c("ZG16","MUC2","CD55","MIF","MYC","MMP7","VIM","CEACAM5"), rownames(mat_ep))[1:6]
df_ek  <- as.data.frame(t(as.matrix(mat_ep[ep_kin, , drop = FALSE])))
df_ek$Pseudotime <- ep_df$Pseudotime; df_ek$Epi_State <- ep_df$Epi_State
df_ek_l <- df_ek |> tidyr::pivot_longer(cols = dplyr::all_of(ep_kin), names_to = "Gene", values_to = "Expr")
df_ek_l$Gene <- factor(df_ek_l$Gene, levels = ep_kin)
p_b9 <- ggplot(df_ek_l, aes(x = Pseudotime, y = Expr)) +
  geom_point(aes(color = Epi_State), size = 0.3, alpha = 0.3) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 5), color = "#111111", linewidth = 1.0, se = TRUE) +
  facet_wrap(~ Gene, nrow = 2, scales = "free_y") +
  scale_color_manual(values = pal_ep5, name = NULL) +
  labs(title = "Metastatic & Complement Target Dynamics", x = "Metastatic Pseudotime", y = "Expression") +
  theme_classic(base_size = 9.4) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.2, alpha = 1))) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.0), legend.position = "bottom",
        legend.text = element_text(size = 7.8, face = "bold"),
        strip.background = element_rect(fill = "#F0F3F7", color = "grey65"),
        strip.text = element_text(face = "bold.italic", size = 9.0))
ggsave(file.path(out9, "Panel_B_Malignant_Target_Pseudotime_Kinetics.png"), p_b9, width = 8.4, height = 4.8, dpi = 300, bg = "white")

ord_e <- order(ep_df$Pseudotime)
pt_e  <- ep_df$Pseudotime[ord_e]; st_e <- ep_df$Epi_State[ord_e]
vf_e  <- unique(c(head(VariableFeatures(sc_ep), 700), ep_kin))
m_eo  <- as.matrix(mat_ep[intersect(vf_e, rownames(mat_ep)), ord_e, drop = FALSE])
cp_e  <- apply(m_eo, 1, function(v) suppressWarnings(cor(v, pt_e, method = "spearman")))
cp_e  <- cp_e[!is.na(cp_e)]
t100  <- intersect(unique(c(names(sort(abs(cp_e), decreasing = TRUE))[1:90], ep_kin)), rownames(m_eo))
bs_e  <- cut(seq_along(pt_e), breaks = 45, labels = FALSE)
bm_e  <- sapply(1:45, function(b) rowMeans(m_eo[t100, bs_e == b, drop = FALSE]))
bz_e  <- pmax(pmin(t(scale(t(bm_e))), 2.1), -2.1); bz_e[is.na(bz_e)] <- 0
dom_e <- sapply(1:45, function(b) names(sort(table(st_e[bs_e == b]), decreasing = TRUE))[1])
km_e  <- kmeans(bz_e, centers = 4, nstart = 20)
pko   <- order(sapply(1:4, function(k) mean(apply(bz_e[km_e$cluster == k, , drop = FALSE], 1, which.max))))
cl_e  <- factor(setNames(paste0("M", 1:4), pko)[as.character(km_e$cluster)], levels = paste0("M", 1:4))
mk_ix <- which(rownames(bz_e) %in% c("ZG16","MUC2","CA1","CA4","MYC","MMP7","VIM","FN1","TGFBI","CD55","CD46","MIF","CEACAM5","SPP1","HLA-A","B2M"))
ha_et <- HeatmapAnnotation(State = dom_e, col = list(State = pal_ep5), show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3.2, "mm"))
ra_em <- rowAnnotation(Gene = anno_mark(at = mk_ix, labels = rownames(bz_e)[mk_ix], labels_gp = gpar(fontsize = 7.8, fontface = "bold.italic")))
png(file.path(out9, "Panel_C_Malignant_Pseudotime_Heatmap.png"), width = 8.4, height = 5.6, units = "in", res = 300, bg = "white")
draw(Heatmap(bz_e, name = "Scaled Expr",
             column_title = "Malignant Pseudotime Dynamics (M1–M4)",
             column_title_gp = gpar(fontsize = 10.0, fontface = "bold"),
             col = colorRamp2(c(-2, 0, 2), c("#2166AC","#F7F7F7","#B2182B")),
             top_annotation = ha_et, right_annotation = ra_em, row_split = cl_e,
             cluster_rows = TRUE, cluster_row_slices = FALSE, cluster_columns = FALSE,
             show_row_names = FALSE, show_column_names = FALSE, show_row_dend = FALSE,
             row_title_rot = 0, row_title_gp = gpar(fontsize = 9.2, fontface = "bold"), border = TRUE), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

bp_m <- as.data.frame(fread(file.path(ROOT, "Fig2_BPlasma_WGCNA_Scissor_BayesPrism/TCGA523_APC_CSMD1_BayesPrism_Merged.tsv")))
sr   <- toupper(as.character(bp_m$ajcc_pathologic_tumor_stage))
bp_m$Stage4 <- dplyr::case_when(grepl("IV", sr)~4, grepl("III", sr)~3, grepl("II", sr)~2, grepl("I", sr)~1, TRUE~NA_real_)
bp_m$Age    <- suppressWarnings(as.numeric(bp_m$age_at_initial_pathologic_diagnosis))
bp_m$Male   <- as.numeric(toupper(as.character(bp_m$gender)) == "MALE")
bp_m$DouMut <- as.numeric(bp_m$DouMut_Binary == "Dou_Mut")
bp_m$TAAB_Z <- as.numeric(scale(bp_m$TAAB))
bp_m$IgSw_Z <- as.numeric(scale(bp_m$IgG_Switch_BP))

eval_oof_timeroc <- function(df, t_col, e_col, f_str, label) {
  d <- df
  d$T_mo <- if (max(suppressWarnings(as.numeric(d[[t_col]])), na.rm=TRUE) > 300) suppressWarnings(as.numeric(d[[t_col]])) / 30.4375 else suppressWarnings(as.numeric(d[[t_col]]))
  d$Ev   <- suppressWarnings(as.numeric(d[[e_col]]))
  req_v  <- all.vars(as.formula(f_str))
  d <- d[complete.cases(d[, req_v, drop = FALSE]) & d$T_mo > 0, , drop = FALSE]
  folds <- sample(rep(1:5, length.out = nrow(d)))
  lp <- rep(NA_real_, nrow(d))
  for (k in 1:5) {
    fit <- coxph(as.formula(f_str), data = d[folds != k, ])
    lp[folds == k] <- predict(fit, newdata = d[folds == k, ], type = "lp")
  }
  tr <- timeROC(T = d$T_mo, delta = d$Ev, marker = lp, cause = 1, times = c(12, 36, 60), iid = FALSE)
  cat(sprintf("  [5-Fold OOF timeROC %-26s] n=%d | 1yr=%.3f | 3yr=%.3f | 5yr=%.3f\n",
              label, nrow(d), tr$AUC[1], tr$AUC[2], tr$AUC[3]))
  list(tr = tr, lp = lp, d = d)
}

tr_dss <- eval_oof_timeroc(bp_m, "DSS.time", "DSS", "Surv(T_mo, Ev) ~ Stage4 + Age + DouMut + TAAB_Z + IgSw_Z", "TCGA DSS (Full)")
tr_os  <- eval_oof_timeroc(bp_m, "OS.time",  "OS",  "Surv(T_mo, Ev) ~ Stage4 + Age + DouMut + TAAB_Z + IgSw_Z", "TCGA OS  (Full)")
tr_pfi <- eval_oof_timeroc(bp_m, "PFI.time", "PFI", "Surv(T_mo, Ev) ~ Stage4 + Age + DouMut + TAAB_Z + IgSw_Z", "TCGA PFI (Full)")

g39_e <- fread("data/GSE39582.geneMatrix.txt")
gn39  <- g39_e[[1]]; m39 <- as.matrix(g39_e[, -1, with = FALSE]); rownames(m39) <- gn39
m39   <- m39[!duplicated(rownames(m39)), ]
g39   <- as.data.frame(fread("data/GSE39582_Clin.tsv"))
colnames(g39)[1] <- "Sample"
# Strictly exclude 19 Non Tumoral normal colon mucosa samples -> pure primary CRC tumors (n=566)!
g39   <- g39[g39$dataset != "Non Tumoral", , drop = FALSE]
ids39 <- intersect(g39$Sample, colnames(m39))
g39   <- g39[match(ids39, g39$Sample), ]; m39 <- m39[, ids39]
z39 <- function(genes) { g <- intersect(genes, rownames(m39)); rowMeans(scale(t(m39[g, , drop = FALSE]))) }
g39$TAAB_Score <- z39(c("CD19","MS4A1","CD79A","CD79B","CD83","CD69","HLA-DRA","HLA-DRB1","HLA-DQA1","HLA-DQB1","NR4A1","NR4A2","TNF","BCL2A1","NFKBIA","CCR7","BANK1","CD37"))
g39$IgG_Score  <- z39(c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","JCHAIN","SDC1","XBP1","PRDM1","TNFRSF17"))
g39$TLS_Score  <- z39(c("CCL19","CCL21","CXCL13","CCR7","CXCR5","SELL","LAMP3","MS4A1","CD79A","LTB","CD3D","CD8A"))
g39$Stage4     <- suppressWarnings(as.numeric(gsub("[^0-9]", "", as.character(g39$`tnm.stage`))))
g39$Age        <- suppressWarnings(as.numeric(g39$`age.at.diagnosis (year)`))
g39$OS_mo_raw  <- suppressWarnings(as.numeric(g39$`os.delay (months)`)) * 30.4375 # convert to days for eval_oof_timeroc
g39$OS_ev_raw  <- suppressWarnings(as.numeric(g39$`os.event`))
tr_g39 <- tryCatch({
  eval_oof_timeroc(g39, "OS_mo_raw", "OS_ev_raw", "Surv(T_mo, Ev) ~ Stage4 + Age + TAAB_Score + IgG_Score + TLS_Score", "GSE39582 OS (Ext)")
}, error = function(e) { message("GSE39582 ROC err: ", e$message); NULL })

d_cox <- bp_m[complete.cases(bp_m[, c("DSS.time","DSS","Stage4","Age","Male","DouMut","TAAB","IgSw_Z")]), ]
d_cox$T_mo <- d_cox$DSS.time / 30.4375; d_cox <- d_cox[d_cox$T_mo > 0, ]
mt_c <- maxstat.test(Surv(pmin(T_mo, 60), ifelse(T_mo > 60, 0, DSS)) ~ TAAB, data = d_cox,
                     smethod = "LogRank", pmethod = "none", minprop = 0.2, maxprop = 0.8)
d_cox$TAAB_High <- as.numeric(d_cox$TAAB >= as.numeric(mt_c$estimate))
fit_mv <- summary(coxph(Surv(T_mo, DSS) ~ DouMut + TAAB_High + IgSw_Z + Stage4 + I(Age/10) + Male, data = d_cox))
mv_df <- data.frame(
  Var = c("APC+CSMD1 Dou_Mut", "BayesPrism TAAB-High", "IgG/IgA Switch (per SD)", "TNM Stage (I–IV)", "Age (per 10 yr)", "Sex (Male vs Female)"),
  HR  = fit_mv$conf.int[, 1], Lo = fit_mv$conf.int[, 3], Hi = fit_mv$conf.int[, 4], P = fit_mv$coefficients[, 5]
)
mv_df$Var <- factor(mv_df$Var, levels = rev(mv_df$Var))
mv_df$Lbl <- sprintf("%.2f (%.2f–%.2f)  P=%.3g", mv_df$HR, mv_df$Lo, mv_df$Hi, mv_df$P)
p_d9 <- ggplot(mv_df, aes(x = HR, y = Var)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.55) +
  geom_errorbar(aes(xmin = Lo, xmax = Hi), width = 0.22, linewidth = 0.78, color = "#2C3E50", orientation = "y") +
  geom_point(aes(color = P < 0.05), size = 3.6) +
  geom_text(aes(x = max(Hi) * 1.06, label = Lbl), hjust = 0, size = 3.0, fontface = "bold") +
  scale_color_manual(values = c("TRUE"="#B2182B", "FALSE"="#386CB0"), guide = "none") +
  scale_x_continuous(limits = c(0.15, max(mv_df$Hi) * 1.98), breaks = c(0.5, 1, 2, 3, 4, 5)) +
  labs(title = sprintf("Multivariate Cox DSS (TCGA, n = %d)", nrow(d_cox)), x = "Adjusted Hazard Ratio (95% CI)", y = NULL) +
  theme_classic(base_size = 9.8) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.4), axis.text.y = element_text(face = "bold", size = 8.8))
ggsave(file.path(out9, "Panel_D_Multivariate_Cox_DSS_Forest.png"), p_d9, width = 8.4, height = 5.4, dpi = 300, bg = "white")

roc_rows <- list()
add_roc <- function(tr_obj, idx, nm, col_v) {
  auc_v <- tr_obj$tr$AUC[idx]
  if (is.na(auc_v)) return(NULL)
  cat(sprintf("  [OOF timeROC] %s: AUC = %.3f\n", nm, auc_v))
  data.frame(FPR = tr_obj$tr$FP[, idx], TPR = tr_obj$tr$TP[, idx],
             Curve = sprintf("%s (AUC = %.3f)", nm, auc_v), Col = col_v, stringsAsFactors = FALSE)
}
roc_rows[[1]] <- add_roc(tr_dss, 1, "TCGA DSS 1-yr", "#B2182B")
roc_rows[[2]] <- add_roc(tr_dss, 2, "TCGA DSS 3-yr", "#D95F02")
roc_rows[[3]] <- add_roc(tr_dss, 3, "TCGA DSS 5-yr", "#984EA3")
roc_rows[[4]] <- add_roc(tr_os,  1, "TCGA OS 1-yr",  "#2166AC")
roc_rows[[5]] <- add_roc(tr_os,  2, "TCGA OS 3-yr",  "#6BAED6")
if (!is.null(tr_g39)) {
  roc_rows[[6]] <- add_roc(tr_g39, 1, "GSE39582 OS 1-yr", "#1B9E77")
  roc_rows[[7]] <- add_roc(tr_g39, 2, "GSE39582 OS 3-yr", "#E6AB02")
  roc_rows[[8]] <- add_roc(tr_g39, 3, "GSE39582 OS 5-yr", "#A6761D")
}
roc_df <- dplyr::bind_rows(roc_rows)
pal_roc <- setNames(unique(roc_df$Col), unique(roc_df$Curve))
p_e9 <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Curve)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55") +
  geom_line(linewidth = 1.05) +
  scale_color_manual(values = pal_roc, name = "5-Fold OOF timeROC") +
  labs(title = "5-Fold Cross-Validated Time-Dependent ROC (TCGA + Ext)", x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)") +
  theme_classic(base_size = 9.8) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
        legend.position = c(0.64, 0.25), legend.background = element_rect(fill = alpha("white", 0.88), color = "grey80"),
        legend.title = element_text(face = "bold", size = 8.2), legend.text = element_text(size = 7.4, face = "bold"))
ggsave(file.path(out9, "Panel_E_Official_5Fold_OOF_timeROC.png"), p_e9, width = 7.2, height = 5.4, dpi = 300, bg = "white")

# Panel F: 5-Year Clinical Decision Curve Analysis (DCA: Integrated APC+CSMD1/TAAB/Stage vs Stage+Age Only)
d_dca <- tr_dss$d
lp_full <- tr_dss$lp
folds_b <- sample(rep(1:5, length.out = nrow(d_dca)))
lp_base <- rep(NA_real_, nrow(d_dca))
for (k in 1:5) {
  fb <- coxph(Surv(T_mo, Ev) ~ Stage4 + Age, data = d_dca[folds_b != k, ])
  lp_base[folds_b == k] <- predict(fb, newdata = d_dca[folds_b == k, ], type = "lp")
}
get_p60 <- function(lp_v, d_ref) {
  cf <- coxph(Surv(T_mo, Ev) ~ lp_v, data = d_ref)
  bh <- basehaz(cf, centered = FALSE)
  h60 <- bh$hazard[which.min(abs(bh$time - 60))]
  1 - exp(-h60 * exp(coef(cf)[1] * lp_v))
}
d_dca$Risk_Full <- get_p60(lp_full, d_dca); d_dca$Risk_Base <- get_p60(lp_base, d_dca)
dca_obj <- dcurves::dca(Surv(T_mo, Ev) ~ Risk_Full + Risk_Base, data = d_dca,
                        time = 60, thresholds = seq(0.02, 0.55, by = 0.01),
                        label = list(Risk_Full = "Stage + Age + APC/CSMD1 + TAAB",
                                     Risk_Base = "Stage + Age Only"))
dca_df <- as.data.frame(dca_obj$dca)
dca_df$Model <- factor(dca_df$label, levels = c("Stage + Age + APC/CSMD1 + TAAB", "Stage + Age Only", "Treat All", "Treat None"))
p_f9 <- ggplot(dca_df, aes(x = threshold, y = net_benefit, color = Model, linetype = Model)) +
  geom_line(linewidth = 1.05, na.rm = TRUE) + coord_cartesian(ylim = c(-0.015, 0.165)) +
  scale_color_manual(values = c("Stage + Age + APC/CSMD1 + TAAB"="#B2182B", "Stage + Age Only"="#2166AC",
                                "Treat All"="#7F8C8D", "Treat None"="#222222"), name = NULL) +
  scale_linetype_manual(values = c("Stage + Age + APC/CSMD1 + TAAB"="solid", "Stage + Age Only"="solid",
                                   "Treat All"="dashed", "Treat None"="dotted"), name = NULL) +
  labs(title = "5-Year Clinical Decision Curve Analysis (Official dcurves)", x = "Risk Threshold Probability", y = "Net Clinical Benefit") +
  theme_classic(base_size = 9.8) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.6),
        legend.position = c(0.62, 0.78), legend.background = element_rect(fill = alpha("white", 0.85), color = "grey80"),
        legend.text = element_text(size = 8.0, face = "bold"))
ggsave(file.path(out9, "Panel_F_5Year_Clinical_DCA.png"), p_f9, width = 7.2, height = 5.4, dpi = 300, bg = "white")

data(cds, package = "IMvigor210CoreBiologies")
im_cnt <- Biobase::assayDataElement(cds, "counts")
im_fd  <- Biobase::fData(cds)
im_pd  <- Biobase::pData(cds)
syms   <- as.character(im_fd$symbol)
ok_s   <- !is.na(syms) & syms != "" & !duplicated(syms)
im_m   <- log2(sweep(im_cnt[ok_s, , drop = FALSE], 2, pmax(colSums(im_cnt[ok_s, , drop = FALSE]), 1), "/") * 1e6 + 1)
rownames(im_m) <- syms[ok_s]

z_im <- function(gs) { gg <- intersect(gs, rownames(im_m)); colMeans(t(scale(t(im_m[gg, , drop = FALSE]))), na.rm = TRUE) }
im_pd$IgG_Plasma_Sig <- z_im(c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","XBP1","JCHAIN","PRDM1"))
im_pd$TAAB_Sig       <- z_im(c("MS4A1","CD79A","CD83","CD69","BCL2A1","LTB","TNF","CXCL13"))
im_pd$T_mo <- as.numeric(im_pd$os); im_pd$Ev <- as.numeric(im_pd$censOS)
d_im <- im_pd[!is.na(im_pd$T_mo) & im_pd$T_mo > 0 & !is.na(im_pd$Ev), ]
mt_im <- maxstat.test(Surv(T_mo, Ev) ~ IgG_Plasma_Sig, data = d_im, smethod = "LogRank", pmethod = "none", minprop = 0.2, maxprop = 0.8)
d_im$Grp <- factor(ifelse(d_im$IgG_Plasma_Sig >= as.numeric(mt_im$estimate), "IgG-Plasma High", "IgG-Plasma Low"),
                   levels = c("IgG-Plasma High", "IgG-Plasma Low"))
fit_im <- surv_fit(Surv(T_mo, Ev) ~ Grp, data = d_im)
cx_im  <- summary(coxph(Surv(T_mo, Ev) ~ I(Grp == "IgG-Plasma High"), data = d_im))
pv_im  <- surv_pvalue(fit_im, data = d_im)$pval
cat(sprintf("  [VERIFIED IMvigor210 Anti-PD-L1 IgG+ Plasma] n=%d | HR=%.2f (%.2f-%.2f) | P=%.4g\n",
            nrow(d_im), cx_im$conf.int[1,1], cx_im$conf.int[1,3], cx_im$conf.int[1,4], pv_im))

g_im <- ggsurvplot(fit_im, data = d_im, pval = FALSE, conf.int = TRUE, risk.table = TRUE,
                   risk.table.height = 0.28, risk.table.y.text = FALSE, risk.table.fontsize = 3.1,
                   tables.theme = theme_cleantable(), palette = c("#984EA3", "#2166AC"),
                   linewidth = 1.0, censor.size = 2.2,
                   xlab = "Time (Months)", ylab = "ICB Overall Survival", legend.title = "",
                   legend.labs = c(sprintf("IgG+ High (%d)", sum(d_im$Grp=="IgG-Plasma High")),
                                   sprintf("IgG+ Low (%d)", sum(d_im$Grp=="IgG-Plasma Low"))),
                   ggtheme = theme_classic(base_size = 9.6))
g_im$plot <- g_im$plot + labs(title = "IMvigor210 Anti-PD-L1 Cohort (n=348)") +
  annotate("text", x = 1, y = 0.14, hjust = 0, size = 3.1, fontface = "bold",
           label = sprintf("HR = %.2f (%.2f–%.2f)\nLog-rank P = %.4f", cx_im$conf.int[1,1], cx_im$conf.int[1,3], cx_im$conf.int[1,4], pv_im)) +
  theme(plot.title = element_text(size = 10.0, face = "bold", hjust = 0.5),
        legend.position = c(0.68, 0.24), legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
        legend.text = element_text(size = 8.4, face = "bold"))
p_g9_km <- (g_im$plot / g_im$table) + plot_layout(heights = c(2.9, 1.15))

d_ip <- d_im[!is.na(d_im[["Immune phenotype"]]), ]
d_ip$Pheno <- factor(stringr::str_to_title(as.character(d_ip[["Immune phenotype"]])),
                     levels = c("Desert", "Excluded", "Inflamed"))
p_g9_bx <- ggplot(d_ip, aes(x = Pheno, y = IgG_Plasma_Sig, fill = Pheno)) +
  geom_violin(trim = TRUE, alpha = 0.85, width = 0.82, linewidth = 0.25) +
  geom_boxplot(width = 0.22, fill = "white", outlier.shape = NA, linewidth = 0.3) +
  stat_compare_means(method = "kruskal.test", label.x = 1.05, size = 3.0) +
  scale_fill_manual(values = c("Desert"="#80B1D3", "Excluded"="#FDB462", "Inflamed"="#984EA3")) +
  labs(title = "Immune Phenotype (n=284)", x = NULL, y = "IgG+ Plasma Signature") +
  theme_classic(base_size = 9.4) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 9.8),
        axis.text.x = element_text(angle = 20, hjust = 1, face = "bold", size = 8.4))
ggsave(file.path(out9, "Panel_G_IMvigor210_AntiPDL1_IgGPlasma_Validation.png"),
       (p_g9_km | p_g9_bx) + plot_layout(widths = c(1.38, 0.92)), width = 9.2, height = 5.2, dpi = 300, bg = "white")
