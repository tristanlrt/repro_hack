library(DESeq2)

args <- commandArgs(trailingOnly = TRUE)
fichier_counts <- args[1]
fichier_samples <- args[2]
fichier_genes <- args[3]
fichier_noms <- args[4]
fichier_ribosome <- args[5]
fichier_trna <- args[6]
fichier_facteurs <- args[7]
fichier_biogenese_ribosome <- args[8]
fichier_biogenese_trna <- args[9]
sortie_table <- args[10]
sortie_resume <- args[11]
sortie_ma_complet <- args[12]
sortie_ma_traduction <- args[13]
sortie_ma_traduction_large <- args[14]
sortie_pca <- args[15]
sortie_volcano <- args[16]

counts <- read.table(fichier_counts, header = TRUE, sep = "\t", comment.char = "#", row.names = 1, check.names = FALSE)
counts <- counts[, 6:ncol(counts)]
colnames(counts) <- sub("\\.bam$", "", basename(colnames(counts)))
rownames(counts) <- sub("^gene-", "", rownames(counts))

samples <- read.table(fichier_samples, header = TRUE, sep = "\t", row.names = 1)
samples <- samples[colnames(counts), , drop = FALSE]
samples$condition <- factor(samples$condition, levels = c("control", "persister"))

dds <- DESeqDataSetFromMatrix(countData = as.matrix(counts), colData = samples, design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, alpha = 0.05)

genes <- read.delim(fichier_genes, header = FALSE, quote = "", stringsAsFactors = FALSE)
genes$id <- sub("^sao:", "", genes$V1)

noms <- read.delim(fichier_noms, quote = "", stringsAsFactors = FALSE)
noms$nom <- ifelse(noms[, 2] == "-", noms[, 3], noms[, 2])

ribosome <- sub("^sao:", "", read.delim(fichier_ribosome, header = FALSE, stringsAsFactors = FALSE)$V2)
trna <- sub("^sao:", "", read.delim(fichier_trna, header = FALSE, stringsAsFactors = FALSE)$V2)
lire_brite <- function(fichier) {
  lignes <- readLines(fichier)
  unique(unlist(regmatches(lignes, gregexpr("SAOUHSC_[0-9A-Za-z]+", lignes))))
}
facteurs <- lire_brite(fichier_facteurs)
biogenese <- c(lire_brite(fichier_biogenese_ribosome), lire_brite(fichier_biogenese_trna))
cds <- genes$id[genes$V2 == "CDS"]
traduction <- intersect(unique(c(ribosome, trna, facteurs)), cds)
traduction_large <- intersect(unique(c(ribosome, trna, facteurs, biogenese)), cds)

table <- data.frame(gene = rownames(res), nom = noms$nom[match(rownames(res), noms[, 1])], as.data.frame(res), stringsAsFactors = FALSE)
table$traduction <- table$gene %in% traduction
table$traduction_large <- table$gene %in% traduction_large
write.table(table, sortie_table, sep = "\t", quote = FALSE, row.names = FALSE)

sig <- !is.na(res$padj) & res$padj < 0.05
trad <- table$traduction
trad_large <- table$traduction_large
resume <- c(
  paste("genes", nrow(res)),
  paste("genes testes", sum(!is.na(res$padj))),
  paste("DEG padj<0.05", sum(sig)),
  paste("up", sum(sig & res$log2FoldChange > 0)),
  paste("down", sum(sig & res$log2FoldChange < 0)),
  paste("genes traduction", sum(trad)),
  paste("genes traduction DEG", sum(trad & sig)),
  paste("genes traduction up", sum(trad & sig & res$log2FoldChange > 0)),
  paste("genes traduction down", sum(trad & sig & res$log2FoldChange < 0)),
  paste("genes traduction large", sum(trad_large)),
  paste("genes traduction large DEG", sum(trad_large & sig)),
  paste("genes traduction large up", sum(trad_large & sig & res$log2FoldChange > 0)),
  paste("genes traduction large down", sum(trad_large & sig & res$log2FoldChange < 0))
)
writeLines(resume, sortie_resume)

ok <- res$baseMean > 0 & !is.na(res$log2FoldChange)
m <- res$baseMean[ok]
lfc <- res$log2FoldChange[ok]
s <- sig[ok]
haut <- lfc > 4
bas <- lfc < -4
lfc <- pmax(pmin(lfc, 4), -4)
couleur <- ifelse(s, rgb(1, 0, 0, 0.6), rgb(0, 0, 0, 0.6))
forme <- ifelse(haut, 17, ifelse(bas, 25, 16))

pdf(sortie_ma_complet, width = 7, height = 6, useDingbats = FALSE)
par(mar = c(5, 5, 2, 2))
plot(m, lfc, log = "x", type = "n", ylim = c(-4.2, 4.2), xaxt = "n", yaxt = "n", bty = "n",
     xlab = "Mean of normalized counts", ylab = expression(log[2] ~ "fold change"))
u <- par("usr")
rect(10^u[1], u[3], 10^u[2], u[4], col = "grey92", border = NA)
abline(v = 10^seq(-1, 5, 1), col = "grey97", lwd = 0.5)
abline(h = seq(-3, 3, 2), col = "grey97", lwd = 0.5)
abline(v = 10^seq(0, 4, 2), h = seq(-4, 4, 2), col = "white", lwd = 1.2)
abline(h = 0, lty = 2, col = "grey40")
points(m, lfc, pch = forme, col = couleur, bg = couleur, cex = ifelse(haut | bas, 0.6, 0.4))
axis(1, at = 10^c(0, 2, 4), labels = expression(10^0, 10^2, 10^4), col = NA, col.ticks = "grey40")
axis(2, at = seq(-4, 4, 2), las = 1, col = NA, col.ticks = "grey40")
dev.off()

# Genes que l'article n'etiquette pas, ajoutes en bleu sur les MA-plots et le
# volcano : serS et thrS, les deux ARNt synthetases les plus en baisse
# (log2FC -4.8 et -3.2). dx / dy = decalage de l'etiquette, propre a chaque figure.
bleu_ajout <- "#08519c"
etiqueter_ajouts <- function(x, y, noms, etiq, taille = 1) {
  for (i in seq_len(nrow(etiq))) {
    j <- which(noms == etiq$nom[i])
    if (length(j) == 1) {
      xt <- x[j] + etiq$dx[i]
      yt <- y[j] + etiq$dy[i]
      segments(x[j], y[j], xt, yt, lwd = 1.5, col = bleu_ajout)
      text(xt, yt, etiq$nom[i], font = 3, cex = taille, col = bleu_ajout,
           pos = ifelse(etiq$dx[i] < 0, 2, 4), offset = 0.2)
    }
  }
}

ma_traduction <- function(liste, fichier) {
  t <- table[liste & !is.na(table$baseMean) & table$baseMean > 0, ]
  t_sig <- !is.na(t$padj) & t$padj < 0.05
  t_trna <- t$gene %in% trna
  x <- log2(t$baseMean)
  y <- t$log2FoldChange

  etiquettes <- data.frame(
    nom = c("frr", "infA", "tsf", "infC", "infB", "pth"),
    dx = c(-1.5, -1, 2, 3, 3, -4),
    dy = c(2, 2.5, 1.5, 0, -0.5, -0.5),
    stringsAsFactors = FALSE
  )

  pdf(fichier, width = 6, height = 6, useDingbats = FALSE)
  par(mar = c(5, 5, 2, 2))
  plot(x, y, type = "n", xlim = c(0, 20), ylim = c(-6, 5), xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n",
       xlab = expression(Log[2] ~ "base Mean"), ylab = expression(Log[2] ~ "Fold Change"))
  axis(1, at = seq(0, 20, 2))
  axis(2, at = -6:5, las = 1)
  abline(h = 0, lty = 2, lwd = 2)
  points(x, y, pch = 16, col = ifelse(t_sig, "red", "grey50"))
  points(x[t_trna], y[t_trna], pch = 1, cex = 1.2, lwd = 1.5)
  for (i in seq_len(nrow(etiquettes))) {
    j <- which(t$nom == etiquettes$nom[i])
    if (length(j) == 1) {
      xt <- x[j] + etiquettes$dx[i]
      yt <- y[j] + etiquettes$dy[i]
      segments(x[j], y[j], xt, yt, lwd = 1.5)
      text(xt, yt, etiquettes$nom[i], font = 3, pos = ifelse(etiquettes$dx[i] < 0, 2, 4), offset = 0.2)
    }
  }
  etiqueter_ajouts(x, y, t$nom, data.frame(nom = c("serS", "thrS"), dx = c(2, 2), dy = c(0, -0.3), stringsAsFactors = FALSE))
  text(0.4, 4.6, "Blue: not labelled in the article", adj = 0, cex = 0.7, col = bleu_ajout)
  legend("bottomleft", c("Significant", "Non-significant"), pch = 16, col = c("red", "grey50"), bty = "n", cex = 0.8)
  legend("bottomright", "AA-tRNA synthetases", pch = 1, pt.lwd = 1.5, text.font = 3, bty = "n", cex = 0.8)
  box(lwd = 2)
  dev.off()
}

ma_traduction(trad, sortie_ma_traduction)
ma_traduction(trad_large, sortie_ma_traduction_large)

# -----------------------------------------------------------------------------
# PCA des 6 echantillons (controle qualite)
# -----------------------------------------------------------------------------
# Comptes stabilises par vst() en mode aveugle (sans utiliser les groupes),
# puis plotPCA() de DESeq2 sur les 500 genes les plus variables.
# Si vst() refuse (trop peu de genes assez exprimes), on passe a
# varianceStabilizingTransformation(), equivalente mais plus lente.
# Textes sans accents : le conteneur tourne en locale "C".
vsd <- tryCatch(vst(dds, blind = TRUE),
                error = function(e) varianceStabilizingTransformation(dds, blind = TRUE))
pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
part <- round(100 * attr(pca, "percentVar"))
nom_ech <- paste0(ifelse(samples[rownames(pca), "condition"] == "persister", "P", "C"),
                  samples[rownames(pca), "replicate"])
couleur_pca <- ifelse(pca$condition == "persister", "#d7301f", "#2c7fb8")

pdf(sortie_pca, width = 7, height = 6, useDingbats = FALSE)
par(mar = c(5, 5, 3, 8))
marge_x <- diff(range(pca$PC1)) * 0.15
marge_y <- diff(range(pca$PC2)) * 0.15
plot(pca$PC1, pca$PC2, col = couleur_pca, pch = 16, cex = 1.8,
     xlim = range(pca$PC1) + c(-marge_x, marge_x), ylim = range(pca$PC2) + c(-marge_y, marge_y),
     xlab = paste0("PC1 (", part[1], "% of variance)"),
     ylab = paste0("PC2 (", part[2], "% of variance)"),
     main = "PCA of the 6 samples (vst, 500 most variable genes)", cex.main = 0.95)
text(pca$PC1, pca$PC2, nom_ech, pos = 3, cex = 0.8, col = "grey30")
legend(par("usr")[2], par("usr")[4], xpd = NA, bty = "n", cex = 0.85,
       legend = c("Persister", "Control"), col = c("#d7301f", "#2c7fb8"), pch = 16)
invisible(dev.off())

# -----------------------------------------------------------------------------
# Volcano plot : log2 fold change vs -log10(padj)
# -----------------------------------------------------------------------------
# Memes seuils que le reste de l'analyse : DEG = padj < 0.05.
# Les genes de la traduction (liste large) sont entoures, comme sur les MA-plots,
# et serS / thrS sont etiquetes en bleu.
# Les padj = 0 (ou tres petits) sont plafonnes pour rester dans le cadre.
v <- table[!is.na(table$padj) & !is.na(table$log2FoldChange), ]
v_sig <- v$padj < 0.05
v_y <- -log10(pmax(v$padj, 1e-300))
plafond <- max(v_y[is.finite(v_y)])

pdf(sortie_volcano, width = 7, height = 6, useDingbats = FALSE)
par(mar = c(5, 5, 3, 2))
plot(v$log2FoldChange, v_y, pch = 16, cex = 0.5,
     col = ifelse(v_sig, rgb(0.84, 0.19, 0.12, 0.6), rgb(0.5, 0.5, 0.5, 0.5)),
     ylim = c(0, plafond * 1.05),
     xlab = expression(log[2] ~ "fold change (persister / control)"),
     ylab = expression(-log[10] ~ "adjusted p-value"),
     main = "Volcano plot (DESeq2, persister vs control)", cex.main = 0.95)
abline(h = -log10(0.05), lty = 2, col = "grey40")
abline(v = 0, lty = 3, col = "grey60")
points(v$log2FoldChange[v$traduction_large], v_y[v$traduction_large], pch = 1, cex = 0.9, lwd = 1.2)
etiqueter_ajouts(v$log2FoldChange, v_y, v$nom,
                 data.frame(nom = c("serS", "thrS"), dx = c(0.5, -0.9), dy = c(7, -5), stringsAsFactors = FALSE),
                 taille = 0.9)
legend("topleft", bty = "n", cex = 0.8,
       legend = c(paste0("padj < 0.05 (", sum(v_sig), ")"), "Not significant", "Translation genes", "padj = 0.05"),
       col = c(rgb(0.84, 0.19, 0.12), "grey50", "black", "grey40"),
       pch = c(16, 16, 1, NA), lty = c(NA, NA, NA, 2))
invisible(dev.off())
