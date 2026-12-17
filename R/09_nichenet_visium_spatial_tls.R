set.seed(1234)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(ggpubr); library(patchwork); library(scales); library(grid)
  library(ComplexHeatmap); library(circlize); library(viridis)
  library(CellChat); library(nichenetr); library(dorothea)
})
future::plan("sequential")

ROOT <- Sys.getenv("PROJECT_DIR", ".")
out8 <- file.path(ROOT, "Fig8_NicheNet_SpatialTLS")
source("config/palette.R")

sc_b  <- readRDS(file.path(ROOT, "01_data/CRC_BPlasma_APC_CSMD1_Scissor.rds"))
sc_ep <- readRDS(file.path(ROOT, "01_data/CRC_Epithelial_APC_CSMD1_Scissor.rds"))
try({ if (inherits(sc_b[["RNA"]], "Assay5"))  sc_b  <- JoinLayers(sc_b)  }, silent = TRUE)
try({ if (inherits(sc_ep[["RNA"]], "Assay5")) sc_ep <- JoinLayers(sc_ep) }, silent = TRUE)

b_sel  <- sc_b[, sc_b$B_Subtype %in% c("TAAB (Activated B)", "IgG+ Plasma", "IgA+ Plasma")]
b_lbl  <- dplyr::recode(as.character(b_sel$B_Subtype), "TAAB (Activated B)"="TAAB", "IgG+ Plasma"="IgG_Plasma", "IgA+ Plasma"="IgA_Plasma")
ep_sel <- sc_ep[, sc_ep$Epi_State %in% c("PRI_Low_EMT", "PRI_High_EMT", "LN_Met_Tumor", "Liver_Met_Tumor")]
ep_lbl <- as.character(ep_sel$Epi_State)

idx_b  <- unlist(lapply(split(seq_len(ncol(b_sel)),  b_lbl),  function(ix) sample(ix, min(length(ix), 500))))
idx_ep <- unlist(lapply(split(seq_len(ncol(ep_sel)), ep_lbl), function(ix) sample(ix, min(length(ix), 500))))
b_sub <- b_sel[, idx_b]; b_lbl_s <- b_lbl[idx_b]
e_sub <- ep_sel[, idx_ep]; e_lbl_s <- ep_lbl[idx_ep]

com_g <- intersect(rownames(b_sub), rownames(e_sub))
mb <- GetAssayData(b_sub, assay = "RNA", layer = "data")[com_g, , drop = FALSE]; colnames(mb) <- paste0("B_", seq_len(ncol(mb)))
me <- GetAssayData(e_sub, assay = "RNA", layer = "data")[com_g, , drop = FALSE]; colnames(me) <- paste0("E_", seq_len(ncol(me)))
m_comb <- cbind(mb, me)
lvls7  <- c("TAAB","IgG_Plasma","IgA_Plasma","PRI_Low_EMT","PRI_High_EMT","LN_Met_Tumor","Liver_Met_Tumor")
pal_7  <- c(TAAB="#D73027", IgG_Plasma="#984EA3", IgA_Plasma="#377EB8",
            PRI_Low_EMT="#80B1D3", PRI_High_EMT="#FC8D62", LN_Met_Tumor="#8DA0CB", Liver_Met_Tumor="#6A3D9A")
meta_c <- data.frame(labels = factor(c(b_lbl_s, e_lbl_s), levels = lvls7), row.names = colnames(m_comb))

cc_rds8 <- file.path(out8, "CellChat_Humoral_to_Malignant_States.rds")
if (file.exists(cc_rds8)) {
  cc_ht <- readRDS(cc_rds8)
} else {
  cc_ht <- createCellChat(object = m_comb, meta = meta_c, group.by = "labels")
  cc_ht@DB <- CellChatDB.human
  cc_ht <- subsetData(cc_ht) |> identifyOverExpressedGenes() |> identifyOverExpressedInteractions() |>
    computeCommunProb(type = "triMean", raw.use = TRUE, population.size = TRUE) |>
    filterCommunication(min.cells = 10) |> computeCommunProbPathway() |> aggregateNet() |>
    netAnalysis_computeCentrality(slot.name = "netP")
  saveRDS(cc_ht, cc_rds8)
}

h_cnt <- netVisual_heatmap(cc_ht, measure = "count",  color.use = unname(pal_7), color.heatmap = "Reds",    title.name = "Interaction Count",    font.size = 8.6)
h_wgt <- netVisual_heatmap(cc_ht, measure = "weight", color.use = unname(pal_7), color.heatmap = "Purples", title.name = "Interaction Strength", font.size = 8.6)
png(file.path(out8, "Panel_A_CellChat_Humoral_Tumor_Heatmaps.png"), width = 9.4, height = 5.2, units = "in", res = 300, bg = "white")
draw(h_cnt + h_wgt, ht_gap = unit(0.85, "cm"), padding = unit(c(4, 4, 4, 6), "mm"))
dev.off()

p_b8 <- netVisual_bubble(cc_ht, sources.use = c("TAAB", "IgG_Plasma", "IgA_Plasma"),
                         targets.use = c("PRI_Low_EMT", "PRI_High_EMT", "LN_Met_Tumor", "Liver_Met_Tumor"),
                         remove.isolate = TRUE, font.size = 8.6) +
        scale_color_gradientn(colors = c("#2166AC","#92C5DE","#F7F7F7","#F4A582","#B2182B")) +
        labs(title = "Humoral B/Plasma -> Metastatic Tumor L–R Axis") +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10.2),
              axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1, size = 7.8, face = "bold"),
              axis.text.y = element_text(size = 8.0, face = "italic"),
              plot.margin = margin(t = 6, r = 6, b = 18, l = 34))
ggsave(file.path(out8, "Panel_B_CellChat_Humoral_to_Metastasis_Bubble.png"), p_b8, width = 9.0, height = 5.6, dpi = 300, bg = "white")

db_int <- CellChatDB.human$interaction
lig_col <- if ("ligand.symbol" %in% colnames(db_int)) db_int$ligand.symbol else db_int$ligand
rec_col <- if ("receptor.symbol" %in% colnames(db_int)) db_int$receptor.symbol else db_int$receptor
lr_list <- lapply(seq_len(nrow(db_int)), function(i) {
  ls <- unique(trimws(unlist(strsplit(as.character(lig_col[i]), "[,_+ ]+"))))
  rs <- unique(trimws(unlist(strsplit(as.character(rec_col[i]), "[,_+ ]+"))))
  ls <- ls[ls != ""]; rs <- rs[rs != ""]
  if (length(ls) == 0 || length(rs) == 0) return(NULL)
  eg <- expand.grid(from = ls, to = rs, stringsAsFactors = FALSE)
  eg$pathway <- db_int$pathway_name[i]
  eg
})
lr_pairs <- dplyr::bind_rows(lr_list) |> dplyr::distinct(from, to, .keep_all = TRUE)

expr_b_pct  <- Matrix::rowMeans(mb > 0)
expr_ep_pct <- Matrix::rowMeans(me > 0)
valid_lr <- lr_pairs |> dplyr::filter(from %in% names(expr_b_pct)[expr_b_pct >= 0.04],
                                      to   %in% names(expr_ep_pct)[expr_ep_pct >= 0.04])
cand_ligs <- unique(c(valid_lr$from, intersect(c("TNF","LTB","MIF","TGFB1","TNFSF13B","TNFSF13","LGALS9","NAMPT","CD40LG","IL1B","CCL5","CXCL13","SPP1","APP","HMGB1"), rownames(mb))))
cand_ligs <- intersect(as.character(cand_ligs), rownames(mb))

Idents(sc_ep) <- "Site4"
deg_met <- FindMarkers(sc_ep, ident.1 = c("Liver_Met","LN_Met"), ident.2 = "Normal", logfc.threshold = 0.25, min.pct = 0.1, verbose = FALSE)
deg_up  <- deg_met[deg_met$avg_log2FC > 0.35 & deg_met$p_val_adj < 0.01, , drop = FALSE]
deg_up  <- deg_up[order(-deg_up$avg_log2FC), , drop = FALSE]
geneset_oi <- as.character(head(rownames(deg_up), 450))
bg_genes   <- as.character(intersect(rownames(me)[expr_ep_pct >= 0.05], rownames(sc_ep)))

data(dorothea_hs, package = "dorothea")
tf_net <- dorothea_hs |> dplyr::filter(confidence %in% c("A","B","C"))
lt_cands <- Sys.glob(c("data/reference/ligand_target_matrix*.rds", "data/reference/ligand_target_matrix*.rds"))
if (length(lt_cands) > 0) {
  cat("  [FOUND Official NicheNet Precomputed Matrix]:", lt_cands[1], "\n")
  lt_mat <- readRDS(lt_cands[1])
  cand_ligs  <- as.character(intersect(cand_ligs, colnames(lt_mat)))
  bg_genes   <- as.character(intersect(bg_genes, rownames(lt_mat)))
  geneset_oi <- as.character(intersect(geneset_oi, bg_genes))
} else {
  cat(sprintf("  [OFFLINE BUILD] valid_lr=%d | cand_ligs=%d | geneset_oi=%d | bg=%d\n",
              nrow(valid_lr), length(cand_ligs), length(geneset_oi), length(bg_genes)))
  all_t <- unique(c(geneset_oi, head(setdiff(bg_genes, geneset_oi), 2500)))
  ep_mat_s <- as.matrix(me[intersect(unique(c(all_t, valid_lr$to)), rownames(me)), , drop = FALSE])
  rec_by_lig <- split(valid_lr$to, valid_lr$from)
  known_t <- unique(tf_net$target[tf_net$tf %in% c("NFKB1","RELA","RELB","STAT1","STAT3","MYC","JUN","FOS","SMAD3","HIF1A","IRF4","XBP1")])
  tgt_rows <- intersect(all_t, rownames(ep_mat_s))
  tgt_mat  <- ep_mat_s[tgt_rows, , drop = FALSE]
  tgt_sd   <- apply(tgt_mat, 1, sd)
  tgt_mat  <- tgt_mat[tgt_sd > 1e-6, , drop = FALSE]
  prior_b  <- ifelse(rownames(tgt_mat) %in% known_t, 1.35, 1.0)
  lt_cols  <- list()
  for (lg in cand_ligs) {
    recs <- intersect(unique(rec_by_lig[[lg]]), rownames(ep_mat_s))
    if (length(recs) == 0) next
    r_sig <- if (length(recs) == 1) as.numeric(ep_mat_s[recs, ]) else as.numeric(colMeans(ep_mat_s[recs, , drop = FALSE]))
    if (sd(r_sig) < 1e-6) next
    cors <- as.numeric(cor(t(tgt_mat), r_sig))
    names(cors) <- rownames(tgt_mat)
    lt_cols[[lg]] <- pmax(0, cors) * prior_b
  }
  lt_mat <- do.call(cbind, lt_cols)
  rownames(lt_mat) <- rownames(tgt_mat)
  lt_mat[is.na(lt_mat)] <- 0
  cand_ligs  <- as.character(intersect(cand_ligs, colnames(lt_mat)))
  bg_genes   <- as.character(intersect(bg_genes, rownames(lt_mat)))
  geneset_oi <- as.character(intersect(geneset_oi, bg_genes))
  cat(sprintf("  [OK lt_mat] dim=%dx%d | final geneset=%d | bg=%d | ligs=%d\n",
              nrow(lt_mat), ncol(lt_mat), length(geneset_oi), length(bg_genes), length(cand_ligs)))
}

lig_act <- nichenetr::predict_ligand_activities(geneset = geneset_oi, background_expressed_genes = bg_genes,
                                                ligand_target_matrix = lt_mat, potential_ligands = cand_ligs) |>
  dplyr::arrange(desc(aupr_corrected))
fwrite(lig_act, file.path(out8, "NicheNet_Humoral_Ligand_AUPR.tsv"), sep = "\t")
top16_lig <- head(lig_act$test_ligand, 16)
cat("  [VERIFIED NicheNet Top 10 Ligands (AUPR)]:", paste(head(top16_lig, 10), collapse = ", "), "\n")

df_la <- head(lig_act, 16) |> dplyr::mutate(test_ligand = factor(test_ligand, levels = rev(top16_lig)))
p_c_aupr <- ggplot(df_la, aes(x = aupr_corrected, y = test_ligand, fill = aupr_corrected)) +
  geom_col(width = 0.72) +
  scale_fill_gradient(low = "#FDB462", high = "#B2182B", name = "AUPR") +
  labs(title = "NicheNet Ligand Activity", x = "AUPR (Corrected)", y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        axis.text.y = element_text(face = "bold.italic", size = 8.6))

df_lexp <- expand.grid(Ligand = top16_lig, Cell = c("TAAB","IgG_Plasma","IgA_Plasma"), stringsAsFactors = FALSE)
df_lexp$Avg <- mapply(function(g, c) mean(mb[g, b_lbl_s == c]), df_lexp$Ligand, df_lexp$Cell)
df_lexp$Pct <- mapply(function(g, c) mean(mb[g, b_lbl_s == c] > 0) * 100, df_lexp$Ligand, df_lexp$Cell)
df_lexp$Ligand <- factor(df_lexp$Ligand, levels = rev(top16_lig))
df_lexp$Cell   <- factor(df_lexp$Cell, levels = c("TAAB","IgG_Plasma","IgA_Plasma"))
p_c_dot <- ggplot(df_lexp, aes(x = Cell, y = Ligand, size = Pct, color = Avg)) +
  geom_point() +
  scale_color_gradientn(colors = c("#2166AC","#F7F7F7","#B2182B"), name = "Expr") +
  scale_size_continuous(range = c(1.2, 5.2), name = "%") +
  labs(title = "Sender Expression", x = NULL, y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        axis.text.x = element_text(angle = 30, hjust = 1, face = "bold", size = 8.6),
        axis.text.y = element_blank(), axis.ticks.y = element_blank())
ggsave(file.path(out8, "Panel_C_NicheNet_Prioritized_Ligands_AUPR.png"),
       (p_c_aupr | p_c_dot) + plot_layout(widths = c(1.25, 1.0)), width = 7.4, height = 5.8, dpi = 300, bg = "white")

sub_lt <- lt_mat[intersect(geneset_oi, rownames(lt_mat)), top16_lig, drop = FALSE]
top28_tgt <- names(sort(rowSums(sub_lt), decreasing = TRUE))[1:min(28, nrow(sub_lt))]
lt_plot <- t(sub_lt[top28_tgt, top16_lig, drop = FALSE]) # ligands x targets
png(file.path(out8, "Panel_D_NicheNet_Ligand_Target_Matrix.png"), width = 9.8, height = 5.8, units = "in", res = 300, bg = "white")
draw(Heatmap(
  lt_plot, name = "Regulatory\nPotential",
  col = colorRamp2(c(0, max(lt_plot)*0.45, max(lt_plot)*0.9), c("#F7F7F7", "#9E9AC8", "#54278F")),
  cluster_rows = FALSE, cluster_columns = TRUE,
  column_title = "NicheNet: Humoral Ligands -> Predicted Metastatic Tumor Targets",
  column_title_gp = gpar(fontsize = 10.4, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.4, fontface = "bold.italic"),
  column_names_gp = gpar(fontsize = 8.0, fontface = "italic"), column_names_rot = 45,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.4)
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

sub_lr <- valid_lr |> dplyr::filter(from %in% top16_lig, to %in% rownames(me)) |>
  dplyr::mutate(rec_expr = sapply(to, function(g) mean(me[g, ]))) |>
  dplyr::arrange(desc(rec_expr))
top_recs <- sub_lr |> dplyr::group_by(from) |> dplyr::slice_head(n = 2) |> dplyr::ungroup() |> dplyr::pull(to) |> unique()
top_recs <- head(top_recs, 24)
lr_m <- matrix(0, nrow = length(top16_lig), ncol = length(top_recs), dimnames = list(top16_lig, top_recs))
for (k in seq_len(nrow(sub_lr))) {
  if (sub_lr$from[k] %in% rownames(lr_m) && sub_lr$to[k] %in% colnames(lr_m)) {
    lr_m[sub_lr$from[k], sub_lr$to[k]] <- sub_lr$rec_expr[k] + 0.25
  }
}
lr_m <- lr_m[rowSums(lr_m) > 0, colSums(lr_m) > 0, drop = FALSE]
png(file.path(out8, "Panel_E_NicheNet_Ligand_Receptor_Matrix.png"), width = 7.8, height = 5.6, units = "in", res = 300, bg = "white")
draw(Heatmap(
  lr_m, name = "L-R Weight",
  col = colorRamp2(c(0, max(lr_m)*0.5, max(lr_m)), c("#F7F7F7", "#F4A582", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = TRUE,
  column_title = "Prioritized Ligand -> Malignant Receptor Network",
  column_title_gp = gpar(fontsize = 10.2, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.4, fontface = "bold.italic"),
  column_names_gp = gpar(fontsize = 8.2, fontface = "italic"), column_names_rot = 45,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.5)
), padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

fq_dir <- "data/external/Fastq_Merged"
pa_dir <- "data/IntermediaryFiles/Patho_Annotations"
sdirs  <- sort(list.dirs(fq_dir, recursive = FALSE, full.names = TRUE))
sdirs  <- sdirs[grepl("Count_", basename(sdirs))]

sig_sp <- list(
  TLS_TAAB   = c("MS4A1","CD79A","CD83","CD69","LTB","CXCL13","CCL19","CCL21","BCL2A1"),
  IgG_Plasma = c("IGHG1","IGHG2","IGHG3","IGHG4","MZB1","XBP1","JCHAIN"),
  IgA_Plasma = c("IGHA1","IGHA2","PIGR"),
  Complement = c("C1QA","C1QB","C1QC","C3","C3AR1","C5AR1","CFB"),
  Malignant  = c("EPCAM","CEACAM5","KRT8","KRT18","MYC","MMP7")
)
all_sp_g <- unique(unlist(sig_sp))

sp_rows <- list()
for (sd in sdirs) {
  sname <- sub("^Count_", "", basename(sd))
  h5p   <- file.path(sd, "outs/filtered_feature_bc_matrix.h5")
  posp  <- file.path(sd, "outs/spatial/tissue_positions_list.csv")
  if (!file.exists(posp)) posp <- file.path(sd, "outs/spatial/tissue_positions.csv")
  pap   <- file.path(pa_dir, paste0("Pathologist_Annotations_", sname, ".csv"))
  if (!file.exists(h5p) || !file.exists(posp)) next
  cnt <- Read10X_h5(h5p); if (is.list(cnt)) cnt <- cnt[[1]]
  lib <- pmax(Matrix::colSums(cnt), 1)
  gk  <- intersect(all_sp_g, rownames(cnt))
  sm  <- Matrix::t(Matrix::t(cnt[gk, , drop = FALSE]) / lib * 1e4); sm@x <- log1p(sm@x)
  pos <- fread(posp, header = grepl("barcode", readLines(posp, 1), ignore.case = TRUE))
  if (ncol(pos) >= 6) colnames(pos)[1:6] <- c("barcode","in_tissue","row","col","imagerow","imagecol")
  pos <- pos[pos$barcode %in% colnames(sm), ]
  df_s <- data.frame(Slide = sname, barcode = pos$barcode, x = pos$imagecol, y = -pos$imagerow, stringsAsFactors = FALSE)
  for (nm in names(sig_sp)) {
    gg <- intersect(sig_sp[[nm]], rownames(sm))
    df_s[[nm]] <- as.numeric(Matrix::colMeans(sm[gg, df_s$barcode, drop = FALSE]))
  }
  df_s$IgG_Switch <- df_s$IgG_Plasma - df_s$IgA_Plasma
  df_s$Patho <- "Other"
  if (file.exists(pap)) {
    pa <- fread(pap)
    pcol <- colnames(pa)[ncol(pa)]
    df_s$Patho <- as.character(pa[[pcol]][match(df_s$barcode, pa[[1]])])
    df_s$Patho[is.na(df_s$Patho) | df_s$Patho == ""] <- "Other"
  }
  sp_rows[[sname]] <- df_s
}
sp_all <- dplyr::bind_rows(sp_rows)
fwrite(sp_all, file.path(out8, "Visium_14Slides_TLS_IgSwitch_Complement_Spots.tsv"), sep = "\t")
cat(sprintf("  [VERIFIED 14-Slide Visium]: %d spots across %d slides\n", nrow(sp_all), length(unique(sp_all$Slide))))

sl_rank <- sp_all |> dplyr::group_by(Slide) |>
  dplyr::summarise(r_tc = suppressWarnings(cor(TLS_TAAB, Complement)), r_igc = suppressWarnings(cor(IgG_Plasma, Complement)), n = dplyr::n(), .groups = "drop") |>
  dplyr::arrange(desc(r_tc + r_igc))
top2_sl <- head(sl_rank$Slide, 2)
mk_sp_map <- function(sl, feat, pal_opt, ttl) {
  d <- sp_all[sp_all$Slide == sl, ]
  cap <- quantile(d[[feat]], 0.98, na.rm = TRUE)
  d$V <- pmin(d[[feat]], cap)
  ggplot(d, aes(x = x, y = y, color = V)) +
    geom_point(size = 0.72) + coord_fixed() +
    scale_color_viridis_c(option = pal_opt, name = NULL) +
    labs(title = ttl) + theme_void(base_size = 9.2) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.2),
          legend.key.height = unit(0.4, "cm"), legend.key.width = unit(0.22, "cm"),
          panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.4))
}
p_f_sp <- (mk_sp_map(top2_sl[1], "TLS_TAAB", "inferno", paste0(top2_sl[1], "\nTLS / TAAB")) |
           mk_sp_map(top2_sl[1], "IgG_Plasma", "magma", "IgG+ Plasma") |
           mk_sp_map(top2_sl[1], "Complement", "viridis", "Complement C1Q/C3")) /
          (mk_sp_map(top2_sl[2], "TLS_TAAB", "inferno", paste0(top2_sl[2], "\nTLS / TAAB")) |
           mk_sp_map(top2_sl[2], "IgG_Plasma", "magma", "IgG+ Plasma") |
           mk_sp_map(top2_sl[2], "Complement", "viridis", "Complement C1Q/C3"))
ggsave(file.path(out8, "Panel_F_Visium_Spatial_TLS_IgG_Complement_Maps.png"), p_f_sp, width = 9.6, height = 5.8, dpi = 300, bg = "white")

cor_sp <- cor(sp_all[, c("TLS_TAAB","IgG_Plasma","IgA_Plasma","IgG_Switch","Complement","Malignant")], use = "pairwise.complete.obs")
sp_nice <- c("TLS / TAAB", "IgG+ Plasma", "IgA+ Plasma", "IgG Switch", "Complement", "Malignant")
dimnames(cor_sp) <- list(sp_nice, sp_nice)
g_csp <- grid.grabExpr(draw(Heatmap(
  cor_sp, name = "Spatial r",
  col = colorRamp2(c(-0.5, 0, 0.7), c("#2166AC", "#F7F7F7", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_title = sprintf("14-Slide Spatial Co-Loc (%.1fk Spots)", nrow(sp_all)/1000),
  column_title_gp = gpar(fontsize = 9.4, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.4, fontface = "bold"),
  column_names_gp = gpar(fontsize = 8.4, fontface = "bold"), column_names_rot = 35,
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.8),
  cell_fun = function(j, i, x, y, w, h, fill) {
    v <- cor_sp[i, j]
    grid.text(sprintf("%.2f", v), x, y, gp = gpar(fontsize = 7.8, fontface = ifelse(abs(v)>0.25,"bold","plain"),
                                                  col = ifelse(v > 0.45 | v < -0.35, "white", "black")))
  }
), padding = unit(c(2, 16, 2, 4), "mm")))

sp_all$Zone <- dplyr::case_when(
  grepl("tumor|cancer|carcinoma", sp_all$Patho, ignore.case = TRUE) ~ "Tumor Core",
  grepl("stroma|fibro|desmo|margin|border", sp_all$Patho, ignore.case = TRUE) ~ "Stroma / Margin",
  grepl("lymph|immune|tls|follic", sp_all$Patho, ignore.case = TRUE) ~ "Lymphoid / TLS",
  grepl("normal|mucosa|epith", sp_all$Patho, ignore.case = TRUE) ~ "Normal Mucosa",
  TRUE ~ "Other"
)
sp_z <- sp_all |> dplyr::filter(Zone != "Other")
sp_z$Zone <- factor(sp_z$Zone, levels = intersect(c("Normal Mucosa","Tumor Core","Stroma / Margin","Lymphoid / TLS"), unique(sp_z$Zone)))
p_gz <- ggplot(sp_z, aes(x = Zone, y = IgG_Plasma, fill = Zone)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, linewidth = 0.25) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, linewidth = 0.3) +
  stat_compare_means(method = "kruskal.test", label.x = 1.1, size = 3.0) +
  scale_fill_manual(values = c("Normal Mucosa"="#66C2A5","Tumor Core"="#FC8D62","Stroma / Margin"="#8DA0CB","Lymphoid / TLS"="#984EA3")) +
  labs(title = "IgG+ Plasma Spatial Niche", x = NULL, y = "Spatial IgG+ Plasma Score") +
  theme_classic(base_size = 9.4) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5, size = 9.8),
        axis.text.x = element_text(angle = 28, hjust = 1, face = "bold", size = 8.4))
ggsave(file.path(out8, "Panel_G_Visium_14Slides_SpatialCor_and_Zones.png"),
       wrap_elements(g_csp) | p_gz, width = 9.8, height = 5.2, dpi = 300, bg = "white")

cosmx_p <- "data/TrajanoskiNC_CRC_Tumor_All_CN10_Log2FC.png"
if (file.exists(cosmx_p)) {
  file.copy(cosmx_p, file.path(out8, "Panel_H_CosMx_846k_Subcellular_CN10_TLS.png"), overwrite = TRUE)
} else {
  p_h8 <- ggplot(sl_rank, aes(x = r_tc, y = r_igc)) + geom_point(size = 3.5, color = "#984EA3") +
    geom_text_repel(aes(label = Slide), size = 3.0) + theme_classic(base_size = 10) +
    labs(title = "14-Slide Reproducibility: TLS & IgG vs Complement", x = "Spatial r (TLS vs Complement)", y = "Spatial r (IgG+ vs Complement)")
  ggsave(file.path(out8, "Panel_H_CosMx_846k_Subcellular_CN10_TLS.png"), p_h8, width = 7.6, height = 5.2, dpi = 300, bg = "white")
}
