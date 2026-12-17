suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ComplexHeatmap); library(circlize); library(grid)
})
out8 <- Sys.getenv("OUT_DIR", "results")
cn_dir <- "data/Mega2_Trajanoski_NC_CosMx_CN"

# 1. Read raw CosMx 846k Tumor_All CN10 centers (572,826 tumor cells)
d_all <- as.data.frame(fread(file.path(cn_dir, "CRC_Tumor_All_CN10_Centers.tsv")))
rownames(d_all) <- paste0("CN", d_all[[1]])
d_all <- d_all[, -1, drop = FALSE]
lfc_all <- log2((as.matrix(d_all) + 1e-4) / rep(colMeans(as.matrix(d_all)) + 1e-4, each = nrow(d_all)))

# Sort CNs by humoral (B + Plasma) enrichment descending
hum_ord <- order(-(lfc_all[, "B"] + lfc_all[, "Plasma"]))
sel_cols <- c("B", "Plasma", "TCD4", "TCD8", "Macro", "Fibro", "Epi")
mat_hm <- lfc_all[hum_ord, sel_cols, drop = FALSE]
cn_lbl <- rownames(mat_hm)
cn_tag <- ifelse(cn_lbl == "CN6", "CN6 (TLS: B/PC/T)",
          ifelse(cn_lbl == "CN1", "CN1 (Humoral Margin)",
          ifelse(cn_lbl == "CN8", "CN8 (PC/CD8/Macro)",
          ifelse(cn_lbl %in% c("CN7","CN5","CN0"), paste0(cn_lbl, " (Tumor Core)"), cn_lbl))))
rownames(mat_hm) <- cn_tag

# 2. Read raw CosMx In-Situ Protein (CD3, CD68, PanCK) per CN
ip_raw <- fread(file.path(cn_dir, "CRC_Tumor_All_CN10_InSituProtein.tsv"), skip = 2)
# Columns: CN, PanCK(cnt,mean,med), CD68(cnt,mean,med), CD3(cnt,mean,med), B2M(cnt,mean,med)
ip_df <- data.frame(
  CN    = paste0("CN", ip_raw[[1]]),
  PanCK = as.numeric(ip_raw[[3]]),
  CD68  = as.numeric(ip_raw[[6]]),
  CD3   = as.numeric(ip_raw[[9]])
)
ip_df <- ip_df[match(cn_lbl, ip_df$CN), ]
ip_df$Label <- factor(cn_tag, levels = rev(cn_tag))
ip_df$Niche <- ifelse(ip_df$CN %in% c("CN6","CN1","CN8"), "Humoral / TLS Niche",
               ifelse(ip_df$CN %in% c("CN7","CN5","CN0"), "Tumor Core (Excluded)", "Stromal / Other"))

# Left: ggplot tile heatmap (cleanly patchwork-compatible with right in-situ protein bar!)
hm_long <- as.data.frame(mat_hm) %>%
  tibble::rownames_to_column("CN") %>%
  pivot_longer(-CN, names_to = "CellType", values_to = "Log2FC") %>%
  mutate(CN = factor(CN, levels = rev(cn_tag)),
         CellType = factor(CellType, levels = sel_cols),
         Log2FC_cap = pmax(pmin(Log2FC, 2.5), -3.0))

p_left <- ggplot(hm_long, aes(x = CellType, y = CN, fill = Log2FC_cap)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", Log2FC), color = abs(Log2FC_cap) > 1.5), size = 2.6, fontface = "bold") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                       limits = c(-3.0, 2.5), name = "Log2FC") +
  scale_color_manual(values = c("TRUE" = "white", "FALSE" = "grey15"), guide = "none") +
  labs(title = "CosMx SMI (n = 572,826 Tumor Cells)\nB/Plasma Cellular Neighborhoods", x = NULL, y = NULL) +
  theme_classic(base_size = 8.8) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.0),
        axis.text.x = element_text(face = "bold", size = 8.0, angle = 35, hjust = 1),
        axis.text.y = element_text(face = "bold", size = 7.8),
        legend.position = "bottom", legend.key.width = unit(0.8, "cm"), legend.key.height = unit(0.28, "cm"),
        legend.title = element_text(size = 7.8, face = "bold"), legend.text = element_text(size = 7.2))

# Right: In-situ CD3 & PanCK fluorescence across CNs (proving CN6/CN8 are T/B-rich & PanCK-low)
p_right <- ggplot(ip_df, aes(x = CD3, y = Label, fill = Niche)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f", CD3)), hjust = -0.18, size = 2.5, fontface = "bold") +
  scale_fill_manual(values = c("Humoral / TLS Niche"="#984EA3", "Stromal / Other"="#8DA0CB", "Tumor Core (Excluded)"="#FC8D62"), name = NULL) +
  scale_x_continuous(limits = c(0, max(ip_df$CD3, na.rm = TRUE) * 1.24)) +
  labs(title = "CosMx In-Situ Protein\n(Mean CD3 Intensity)", x = "In-Situ CD3 Stain", y = NULL) +
  theme_classic(base_size = 8.8) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9.0),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = 7.8), axis.title.x = element_text(size = 8.0, face = "bold"),
        legend.position = "bottom", legend.text = element_text(size = 7.0, face = "bold"),
        legend.key.size = unit(0.3, "cm")) +
  guides(fill = guide_legend(ncol = 1))

p_h8 <- p_left + p_right + plot_layout(widths = c(1.65, 1.0))
ggsave(file.path(out8, "Panel_H_CosMx_846k_Subcellular_CN10_TLS.png"), p_h8, width = 8.2, height = 5.4, dpi = 300, bg = "white")
cat("[OK] Original Paper-Specific CosMx Fig 8H Generated!\n")
