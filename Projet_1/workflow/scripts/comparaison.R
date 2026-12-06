library(DESeq2)

args <- commandArgs(trailingOnly = TRUE)
fichier_samples <- args[1]
fichier_auteurs <- args[2]
reference <- args[3]
sortie_echantillons <- args[4]
sortie_variantes <- args[5]
sortie_genes <- args[6]
sortie_resume <- args[7]
sortie_figure <- args[8]
variantes <- args[9:length(args)]

samples <- read.table(fichier_samples, header = TRUE, sep = "\t", row.names = 1)
samples$condition <- factor(samples$condition, levels = c("control", "persister"))

nombre <- function(lignes, motif) {
  l <- grep(motif, lignes, value = TRUE)[1]
  if (is.na(l)) return(NA)
  as.numeric(gsub(",", "", sub(paste0(".*", motif, "[^0-9]*([0-9,]+).*"), "\\1", l)))
}

lire_counts <- function(variante) {
  counts <- read.table(file.path("results/counts", variante, "counts.txt"), header = TRUE, sep = "\t",
                       comment.char = "#", row.names = 1, check.names = FALSE)
  counts <- counts[, 6:ncol(counts)]
  colnames(counts) <- sub("\\.bam$", "", basename(colnames(counts)))
  rownames(counts) <- sub("^gene-", "", rownames(counts))
  counts
}

lancer_deseq2 <- function(counts) {
  dds <- DESeqDataSetFromMatrix(countData = as.matrix(counts), colData = samples[colnames(counts), , drop = FALSE], design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  as.data.frame(results(dds, alpha = 0.05))
}

auteurs <- read.delim(gzfile(fichier_auteurs), quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
rownames(auteurs) <- auteurs$Name
colonnes_auteurs <- c(SRR10379721 = "IP1", SRR10379722 = "IP2", SRR10379723 = "IP3",
                      SRR10379724 = "ctrl4", SRR10379725 = "ctrl5", SRR10379726 = "ctrl6")
auteurs_sig <- !is.na(auteurs$padj) & auteurs$padj < 0.05

echantillons <- NULL
bilan <- NULL
resultats <- list()
counts_variantes <- list()

for (v in variantes) {
  counts <- lire_counts(v)
  counts_variantes[[v]] <- counts
  for (srr in colnames(counts)) {
    cut <- readLines(file.path("logs/cutadapt", v, paste0(srr, ".log")))
    bow <- readLines(file.path("logs/bowtie", v, paste0(srr, ".log")))
    lectures <- nombre(cut, "Total reads processed")
    alignees <- nombre(bow, "reads with at least one reported alignment")
    echantillons <- rbind(echantillons, data.frame(
      variante = v, echantillon = srr, condition = samples[srr, "condition"],
      lectures = lectures,
      avec_adaptateur = nombre(cut, "Reads with adapters"),
      trop_courtes = nombre(cut, "Reads that were too short"),
      gardees = nombre(cut, "Reads written \\(passing filters\\)"),
      bases_coupees_qualite = nombre(cut, "Quality-trimmed"),
      alignees = alignees,
      pct_alignement = round(100 * alignees / nombre(bow, "reads processed"), 1),
      assignees = sum(counts[, srr]),
      stringsAsFactors = FALSE))
  }
  resultats[[v]] <- lancer_deseq2(counts)
}

ref <- resultats[[reference]]
ref_sig <- !is.na(ref$padj) & ref$padj < 0.05
names(ref_sig) <- rownames(ref)

for (v in variantes) {
  r <- resultats[[v]]
  sig <- !is.na(r$padj) & r$padj < 0.05
  names(sig) <- rownames(r)
  communs <- intersect(rownames(r), rownames(auteurs))
  ok <- !is.na(r[communs, "log2FoldChange"]) & !is.na(auteurs[communs, "log2FoldChange"])
  bilan <- rbind(bilan, data.frame(
    variante = v,
    genes_testes = sum(!is.na(r$padj)),
    DEG = sum(sig),
    up = sum(sig & r$log2FoldChange > 0),
    down = sum(sig & r$log2FoldChange < 0),
    DEG_communs_reference = sum(sig & ref_sig[rownames(r)]),
    DEG_differents_reference = sum(sig != ref_sig[rownames(r)]),
    DEG_communs_auteurs = sum(sig[communs] & auteurs_sig[match(communs, auteurs$Name)]),
    DEG_nous_seulement = sum(sig[communs] & !auteurs_sig[match(communs, auteurs$Name)]),
    DEG_auteurs_seulement = sum(!sig[communs] & auteurs_sig[match(communs, auteurs$Name)]),
    r_log2FC_auteurs = round(cor(r[communs, "log2FoldChange"][ok], auteurs[communs, "log2FoldChange"][ok]), 3),
    r_baseMean_auteurs = round(cor(log10(r[communs, "baseMean"] + 1), log10(auteurs[communs, "baseMean"] + 1)), 3),
    stringsAsFactors = FALSE))
}

communs <- intersect(rownames(ref), rownames(auteurs))
counts_ref <- counts_variantes[[reference]]
genes <- data.frame(
  gene = communs,
  log2FC_nous = round(ref[communs, "log2FoldChange"], 3),
  padj_nous = signif(ref[communs, "padj"], 3),
  log2FC_auteurs = round(auteurs[communs, "log2FoldChange"], 3),
  padj_auteurs = signif(auteurs[communs, "padj"], 3),
  lectures_nous = rowSums(counts_ref[communs, names(colonnes_auteurs)]),
  lectures_auteurs = rowSums(auteurs[communs, colonnes_auteurs]),
  DEG_nous = ref_sig[communs],
  DEG_auteurs = auteurs_sig[match(communs, auteurs$Name)],
  stringsAsFactors = FALSE)

ech_ref <- echantillons[echantillons$variante == reference, ]
assignees_auteurs <- colSums(auteurs[, colonnes_auteurs], na.rm = TRUE)
names(assignees_auteurs) <- names(colonnes_auteurs)
b <- bilan[bilan$variante == reference, ]
zero_auteurs <- genes$lectures_auteurs == 0 & genes$lectures_nous > 0

proche_seuil <- function(seuls, padj_autre) {
  p <- padj_autre[seuls]
  paste(sum(seuls), "genes /", sum(is.na(p)), "NA /", sum(p < 0.1, na.rm = TRUE), "padj < 0.1 /",
        sum(p < 0.2, na.rm = TRUE), "padj < 0.2 / mediane", round(median(p, na.rm = TRUE), 3))
}

g <- genes[!is.na(genes$log2FC_nous) & !is.na(genes$log2FC_auteurs), ]
ecart <- abs(g$log2FC_nous - g$log2FC_auteurs)
classes <- c("< 100", "100 - 1 000", "1 000 - 10 000", "> 10 000")
classe <- cut((g$lectures_nous + g$lectures_auteurs) / 2, c(-1, 100, 1000, 10000, Inf), labels = classes)
par_classe <- paste(" ", classes, "lectures :", table(classe), "genes,", tapply(ecart > 1, classe, sum),
                    "avec un ecart de log2FC > 1, ecart median", round(tapply(ecart, classe, median), 2))

resume <- c(
  "Comparaison avec les auteurs (table DESeq2 deposee sur GEO, GSE139659)",
  paste("DEG auteurs :", sum(auteurs_sig), "dont up", sum(auteurs_sig & auteurs$log2FoldChange > 0), "et down", sum(auteurs_sig & auteurs$log2FoldChange < 0)),
  paste("DEG nous (", reference, ") :", b$DEG, "dont up", b$up, "et down", b$down),
  paste("DEG communs :", b$DEG_communs_auteurs, "/ nous seulement :", b$DEG_nous_seulement, "/ auteurs seulement :", b$DEG_auteurs_seulement),
  paste("DEG communs de sens oppose :", sum(genes$DEG_nous & genes$DEG_auteurs & sign(genes$log2FC_nous) != sign(genes$log2FC_auteurs))),
  paste("Correlation log2FC :", b$r_log2FC_auteurs, "/ correlation baseMean (log10) :", b$r_baseMean_auteurs),
  paste("Genes absents de notre annotation :", nrow(auteurs) - length(communs)),
  paste("Genes a 0 lecture chez les auteurs :", sum(genes$lectures_auteurs == 0), "dont", sum(zero_auteurs), "comptes chez nous :",
        paste(genes$gene[zero_auteurs][order(-genes$lectures_nous[zero_auteurs])], collapse = " ")),
  "Lectures assignees par echantillon (millions, nous / auteurs) :",
  paste(" ", ech_ref$echantillon, round(ech_ref$assignees / 1e6, 2), "/", round(assignees_auteurs[ech_ref$echantillon] / 1e6, 2)),
  "DEG non communs : padj dans l'autre analyse",
  paste("  DEG nous seulement, padj auteurs :", proche_seuil(genes$DEG_nous & !genes$DEG_auteurs, genes$padj_auteurs)),
  paste("  DEG auteurs seulement, padj nous :", proche_seuil(!genes$DEG_nous & genes$DEG_auteurs, genes$padj_nous)),
  paste("Ecart de log2FC avec les auteurs selon le nombre moyen de lectures du gene (", nrow(g), "genes ) :"),
  par_classe,
  "",
  "Variantes de cutadapt (DEG, communs avec la reference, communs avec les auteurs, correlation log2FC avec les auteurs)",
  paste(" ", bilan$variante, ":", bilan$DEG, "DEG,", bilan$DEG_communs_reference, "communs avec", reference, ",",
        bilan$DEG_communs_auteurs, "communs avec les auteurs, r =", bilan$r_log2FC_auteurs)
)

write.table(echantillons, sortie_echantillons, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bilan, sortie_variantes, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(genes, sortie_genes, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(resume, sortie_resume)

groupe <- ifelse(g$DEG_nous & g$DEG_auteurs, "communs",
          ifelse(g$DEG_nous, "nous", ifelse(g$DEG_auteurs, "auteurs", "aucun")))
couleurs <- c(aucun = rgb(0.5, 0.5, 0.5, 0.4), communs = rgb(0.84, 0.19, 0.12, 0.6),
              nous = rgb(0.95, 0.6, 0, 0.9), auteurs = rgb(0.17, 0.5, 0.72, 0.9))
couleurs_classe <- c("#d7301f", "#fc8d59", "#9ecae1", "grey80")
names(couleurs_classe) <- classes
limite <- max(abs(c(g$log2FC_nous, g$log2FC_auteurs)))

nuage <- function(ordre, col, titre) {
  plot(g$log2FC_auteurs[ordre], g$log2FC_nous[ordre], pch = 16, cex = 0.5, col = col[ordre],
       xlim = c(-limite, limite), ylim = c(-limite, limite), asp = 1,
       xlab = expression(log[2] ~ "fold change, authors (GEO)"),
       ylab = expression(log[2] ~ "fold change, our reproduction"), main = titre, cex.main = 0.95)
  abline(0, 1, lty = 2, col = "grey40")
  abline(h = 0, v = 0, lty = 3, col = "grey60")
}

pdf(sortie_figure, width = 13, height = 6.5, useDingbats = FALSE)
par(mfrow = c(1, 2), mar = c(5, 5, 3, 2))
nuage(order(match(groupe, names(couleurs))), couleurs[groupe],
      paste0("A. DEG status (r = ", b$r_log2FC_auteurs, ", ", nrow(g), " genes)"))
legend("topleft", bty = "n", cex = 0.8, pch = c(16, 16, 16, 16, NA), lty = c(NA, NA, NA, NA, 2),
       col = c(couleurs[c("communs", "nous", "auteurs", "aucun")], "grey40"),
       legend = c(paste0("DEG in both (", sum(groupe == "communs"), ")"),
                  paste0("DEG only in our analysis (", sum(groupe == "nous"), ")"),
                  paste0("DEG only for the authors (", sum(groupe == "auteurs"), ")"),
                  paste0("DEG in neither (", sum(groupe == "aucun"), ")"),
                  "y = x"))
nuage(order(-as.integer(classe)), couleurs_classe[as.integer(classe)], "B. Mean read count per gene")
legend("topleft", bty = "n", cex = 0.8, pch = 16, col = couleurs_classe, title = "Mean reads (|difference| > 1)",
       legend = paste0(classes, " (", tapply(ecart > 1, classe, sum), " / ", table(classe), ")"))
invisible(dev.off())
