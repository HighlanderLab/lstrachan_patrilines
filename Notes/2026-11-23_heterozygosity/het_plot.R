suppressMessages(library(ggplot2))
T <- commandArgs(TRUE)[1]
h <- read.table(file.path(T, "markers_het.het"), header = TRUE)          # all 288 after marker QC
h2 <- read.table(file.path(T, "allInd_het.het"), header = TRUE)         # 284 after --mind (limits computed here)
s <- read.csv("SNP_samples_2022.csv")
mind <- read.table("Slov_fM_QC_allInd.irem")$V2
h$type <- factor(c(dpc = "DPC", queen = "Queen", worker = "Worker")[s$biotype[match(h$IID, s$snp_id)]], levels = c("Worker", "Queen", "DPC"))
md <- median(h2$F); ma <- mad(h2$F)
h$status <- ifelse(h$IID %in% mind, "Removed by --mind (missingness > 10%)",
             ifelse(abs((h$F - md) / ma) > 5, "Removed by heterozygosity filter (|z| > 5)", "Kept"))
h$status <- factor(h$status, levels = c("Kept", "Removed by --mind (missingness > 10%)", "Removed by heterozygosity filter (|z| > 5)"))
set.seed(1); h$y <- as.numeric(h$type) + ifelse(h$type == "Worker", runif(nrow(h), -0.28, 0.28), 0)
lab <- h[h$IID %in% c("B0003549", "B0003550", "B0003710", "B0003370"), ]
lab$txt <- paste0(lab$IID, "  F = ", sprintf("%.2f", lab$F), ifelse(lab$IID == "B0003550", "  (z = 4.1, inbred but\nits 31 workers fit perfectly)", ""))
pos <- data.frame(IID = c("B0003549", "B0003550", "B0003710", "B0003370"), lx = c(0.72, 0.53, -0.5, -1.55), ly = c(3.3, 3.45, 2.3, 1.3))
lab <- merge(lab, pos, by = "IID")
lab$txt[lab$IID == "B0003550"] <- "B0003550  F = 0.20 (z = 4.1)
inbred queen; its 31 workers fit perfectly"
lim <- data.frame(x = md + c(-5, 5, -3, 3) * ma, k = c("±5 robust SD (proposed)", "±5 robust SD (proposed)", "±3 robust SD", "±3 robust SD"))
p <- ggplot(h, aes(F, y)) +
  geom_vline(data = lim, aes(xintercept = x, linetype = k), colour = "#52514e", linewidth = 0.5) +
  geom_vline(xintercept = md, colour = "#c3c2b7", linewidth = 0.4) +
  geom_point(aes(colour = status, shape = status, size = status), stroke = 0.9) +
  geom_segment(data = lab, aes(x = F, y = y, xend = lx, yend = ly - 0.06), colour = "#52514e", linewidth = 0.4) +
  geom_text(data = lab, aes(x = lx, y = ly, label = txt), size = 3.4, colour = "#0b0b0b", lineheight = 0.9, vjust = 0, hjust = 0.5) +
  scale_colour_manual(NULL, values = c("#9a9993", "#2a78d6", "#eb6834")) +
  scale_shape_manual(NULL, values = c(16, 17, 18)) +
  scale_size_manual(NULL, values = c(2.6, 3, 4.5)) +
  scale_x_continuous(breaks = seq(-1.5, 0.75, 0.25)) +
  scale_linetype_manual(NULL, values = c("±5 robust SD (proposed)" = "dashed", "±3 robust SD" = "dotted")) +
  scale_y_continuous(breaks = 1:3, labels = c("Worker\n(n = 274)", "Queen\n(n = 9)", "DPC\n(n = 5)"), limits = c(0.5, 3.9)) +
  labs(x = "Heterozygosity-based inbreeding coefficient F (PLINK --het)   ← too heterozygous   |   too homozygous →", y = NULL,
       title = "Real data: per-sample heterozygosity (1,658 markers after marker QC)",
       subtitle = sprintf("Limits: median %.3f ± k × MAD %.3f, computed on the 284 samples that pass --mind", md, ma)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#ecebe7"),
        legend.position = "bottom", legend.box = "vertical", plot.background = element_rect(fill = "#fcfcfb", colour = NA),
        plot.title = element_text(face = "bold"), axis.text.y = element_text(colour = "#0b0b0b"), plot.subtitle = element_text(colour = "#52514e"))
ggsave(file.path(T, "heterozygosity_F.png"), p, width = 11, height = 6.2, dpi = 130)
