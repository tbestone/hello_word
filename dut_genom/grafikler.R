#!/usr/bin/env Rscript
# Popülasyon genetiği grafikleri: PCA, ADMIXTURE, nükleotit çeşitliliği (π)
# Kullanım: Rscript grafikler.R <15_popgen klasörü> <pop_dosyası|NA>
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]; popf <- if (length(args) > 1) args[2] else "NA"

pop <- NULL
if (popf != "NA" && file.exists(popf)) {
  pop <- read.table(popf, sep = "\t", col.names = c("ID", "Pop"), stringsAsFactors = FALSE)
}

# --- PCA ---------------------------------------------------------------------
ev <- file.path(d, "pca.eigenvec")
if (file.exists(ev)) {
  pc  <- read.table(ev); colnames(pc) <- c("FID", "ID", paste0("PC", 1:(ncol(pc) - 2)))
  val <- scan(file.path(d, "pca.eigenval"), quiet = TRUE); pve <- round(100 * val / sum(val), 1)
  if (!is.null(pop)) pc <- merge(pc, pop, by = "ID", all.x = TRUE) else pc$Pop <- "tümü"
  p <- ggplot(pc, aes(PC1, PC2, colour = Pop, label = ID)) +
    geom_point(size = 3) + geom_text(vjust = -0.8, size = 2.5, show.legend = FALSE) +
    labs(x = paste0("PC1 (", pve[1], "%)"), y = paste0("PC2 (", pve[2], "%)"),
         title = "Dut örnekleri — PCA") + theme_bw()
  ggsave(file.path(d, "PCA.pdf"), p, width = 7, height = 6)
}

# --- ADMIXTURE ---------------------------------------------------------------
fam <- file.path(d, "pruned.fam")
qs  <- list.files(d, pattern = "^pruned\\.[0-9]+\\.Q$", full.names = TRUE)
if (file.exists(fam) && length(qs) > 0) {
  ids <- read.table(fam)$V2
  pdf(file.path(d, "ADMIXTURE.pdf"), width = 10, height = 3)
  for (q in qs[order(as.numeric(sub(".*pruned\\.([0-9]+)\\.Q$", "\\1", qs)))]) {
    m <- as.matrix(read.table(q)); k <- ncol(m)
    o <- order(apply(m, 1, which.max))
    barplot(t(m[o, , drop = FALSE]), col = rainbow(k), border = NA, space = 0,
            names.arg = ids[o], las = 2, cex.names = 0.5, main = paste("K =", k))
  }
  invisible(dev.off())
}

# --- CV hatası ---------------------------------------------------------------
cvf <- file.path(d, "admixture_CV.txt")
if (file.exists(cvf) && file.info(cvf)$size > 0) {
  cv <- read.table(text = sub(".*K=([0-9]+)\\): ([0-9.]+)", "\\1 \\2", readLines(cvf)))
  colnames(cv) <- c("K", "CV")
  p <- ggplot(cv, aes(K, CV)) + geom_line() + geom_point() + theme_bw() +
    labs(title = "ADMIXTURE çapraz doğrulama hatası")
  ggsave(file.path(d, "ADMIXTURE_CV.pdf"), p, width = 5, height = 4)
}

# --- Nükleotit çeşitliliği ---------------------------------------------------
pif <- file.path(d, "pi.windowed.pi")
if (file.exists(pif)) {
  pi <- read.table(pif, header = TRUE)
  p <- ggplot(pi, aes(BIN_START / 1e6, PI)) + geom_point(size = 0.4, alpha = 0.6) +
    facet_wrap(~CHROM, scales = "free_x") + theme_bw() +
    labs(x = "Pozisyon (Mb)", y = expression(pi), title = "100 kb pencerelerde nükleotit çeşitliliği")
  ggsave(file.path(d, "pi.pdf"), p, width = 12, height = 8)
}
cat("Grafikler oluşturuldu:", d, "\n")
