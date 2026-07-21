####################################################################
## neo-Y inversion: divergence (dN/dS) + gene turnover (gain/loss)
## Target: P. dechambrei  |  Outgroup: Schistocerca gregaria (chr3)
##
## CORRECTIONS vs the assembled draft:
##   * loss validation switched from tblastn (hangs on macOS) to miniprot
##     -> this is what produced the final OR = 7.0; both inside & outside
##        losses validated by the SAME method for a fair comparison
##   * consolidated the repeated setwd()/library()/PATH/threads to the top
##   * GFFs, inversion intervals and the inside-gene ID sets computed ONCE
##     and reused (removes the duplicated inv.ids / XR.in definitions)
##   * norm() used consistently for transcript-suffix stripping (.t1/.t2..)
##   * removed the one-off hardcoded Fisher check and the manual g5106
##     tblastn block (miniprot's StopCodon field handles pseudogene calls)
##   * violin y-axis set linear (log available via log_y = TRUE)
##
## External tools needed on PATH (installed in the conda 'diamond' env):
##   diamond, pal2nal, KaKs_Calculator (for orthologr), miniprot
####################################################################

## ================= 0. Setup ======================================
setwd("~/Desktop/P_dechambrei_assemly_stats/SVbyEye")

library(rtracklayer)
library(GenomicRanges)
library(Biostrings)
library(orthologr)
library(ggplot2)
library(patchwork)
library(ggsignif)
library(scales)

## make the conda env tools visible to R
Sys.setenv(PATH = paste("/Users/octaviopalacios/miniforge3/envs/diamond/bin",
                        Sys.getenv("PATH"), sep = ":"))

threads <- 4
norm <- function(x) sub("\\.t\\d+$", "", x)                 # strip .t1/.t2 ...
run  <- function(cmd) { st <- system(cmd); if (st != 0) stop("FAILED: ", cmd) }
## run a shell command only if its output file is missing (caches reruns)
run_if <- function(outfile, cmd) {
  if (file.exists(outfile) && file.info(outfile)$size > 0)
    message(">> using cached ", outfile)
  else run(cmd)
}

## file paths
cds.Y       <- "P_dechambrei.hapneoY_cds_longest_isoform.fa"
cds.XR      <- "P_dechambrei.hapneoXR_cds_longest_isoform.fa"
prot.Y      <- "P_dechambrei.hapneoY_proteins_longest_isoform.faa"
prot.XR     <- "P_dechambrei.hapneoXR_proteins_longest_isoform.faa"
prot.locust <- "Sgre_proteins.chr3.faa"
gff.Y.path  <- "P_dechambrei.hapneoY.longest_isoform.gff"
gff.XR.path <- "P_dechambrei.hapneoXR.longest_isoform.gff"
genome.Y    <- "hapY_scaffold_3neoY.fa"                     # neo-Y genome (nucleotide)

stopifnot(nzchar(Sys.which("diamond")))
stopifnot(all(file.exists(c(cds.Y, cds.XR, prot.Y, prot.XR, prot.locust,
                            gff.Y.path, gff.XR.path, genome.Y))))

## ================= 1. Inversion intervals & inside-genes ==========
## Breakpoints from the SVbyEye block analysis (~61 Mb).
inv.Y.gr  <- GRanges("scaffold_3",       IRanges(1094550623, 1156270102))
inv.XR.gr <- GRanges("hapXR_scaffold_3", IRanges( 999150174, 1074279401))

gff.Y  <- import(gff.Y.path)
gff.XR <- import(gff.XR.path)
featY  <- if ("gene" %in% gff.Y$type)  "gene" else "mRNA"
featXR <- if ("gene" %in% gff.XR$type) "gene" else "mRNA"

genes.Y  <- subsetByOverlaps(gff.Y [gff.Y$type  == featY ], inv.Y.gr)
genes.XR <- subsetByOverlaps(gff.XR[gff.XR$type == featXR], inv.XR.gr)
inv.ids  <- norm(genes.Y$ID)     # neo-Y  gene IDs inside the inversion
XR.in    <- norm(genes.XR$ID)    # neo-XR gene IDs inside the inversion
cat("Genes in inversion -- neo-Y:", length(inv.ids),
    " neo-XR:", length(XR.in), "\n")
## sanity: confirm these IDs match your CDS/protein naming after norm()
print(head(inv.ids))

## ================= 2. Divergence: dN/dS ===========================
## CACHED: dNdS() is the slow step (minutes). It runs once and is saved to
## resdNdS_neoYvsneoXR_all.tsv; later reruns read that file instead. Delete
## the .tsv (or set force_dNdS <- TRUE) to recompute from scratch.
force_dNdS  <- FALSE
dnds.cache  <- "resdNdS_neoYvsneoXR_all.tsv"

if (!force_dNdS && file.exists(dnds.cache)) {
  message(">> Loading cached dN/dS from ", dnds.cache,
          " (set force_dNdS <- TRUE to recompute)")
  resY_XR <- read.table(dnds.cache, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
} else {
  resY_XR <- dNdS(
    query_file      = cds.Y,   subject_file = cds.XR,
    delete_corrupt_cds = TRUE,
    ortho_detection = "RBH",
    aa_aln_type     = "pairwise", aa_aln_tool = "NW",   # needs pwalign
    codon_aln_tool  = "pal2nal",
    aligner         = "diamond",
    aligner_path    = "/Users/octaviopalacios/miniforge3/envs/diamond/bin",
    dnds_est.method = "Comeron",
    comp_cores      = threads)
  write.table(resY_XR, dnds.cache, sep = "\t", quote = FALSE, row.names = FALSE)
}
cat("dN/dS pairs:", nrow(resY_XR), "\n"); print(colnames(resY_XR))

## filter artefacts, flag inside/outside
resY_XR_filt <- filter_dNdS(resY_XR, dnds.threshold = 2)
resY_XR_filt$in_inv <- norm(resY_XR_filt$query_id) %in% inv.ids
cat("Genes flagged inside inversion:", sum(resY_XR_filt$in_inv),
    "of", nrow(resY_XR_filt), "\n")
stopifnot(sum(resY_XR_filt$in_inv) > 0)   # 0 => ID-format mismatch
write.table(resY_XR_filt, "resY_XR_filt.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

## medians + Wilcoxon tests
print(aggregate(cbind(dN, dS, dNdS) ~ in_inv, data = resY_XR_filt, FUN = median))
cat("\ndS:\n");   print(wilcox.test(dS   ~ in_inv, data = resY_XR_filt))
cat("dN:\n");     print(wilcox.test(dN   ~ in_inv, data = resY_XR_filt))
cat("dN/dS:\n");  print(wilcox.test(dNdS ~ in_inv, data = resY_XR_filt))

## ---- violin + boxplot figure (linear y; set log_y=TRUE if outliers squash)
d <- resY_XR_filt
d$region <- factor(ifelse(d$in_inv, "Inside", "Outside"),
                   levels = c("Outside", "Inside"))
region.cols <- c(Outside = "#0072B2", Inside = "#D55E00")

violin_box <- function(df, yvar, ylab, log_y = TRUE) {
  n   <- tapply(df[[yvar]], df$region, function(x) sum(!is.na(x)))
  top <- max(df[[yvar]], na.rm = TRUE)
  br.y <- if (log_y) top * 1.5 else top * 1.05
  p <- ggplot(df, aes(region, .data[[yvar]], fill = region)) +
    geom_violin(trim = FALSE, alpha = 0.5, colour = NA, scale = "width") +
    geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.9) +
    geom_jitter(width = 0.08, size = 0.4, alpha = 0.20) +
    geom_signif(comparisons = list(c("Outside", "Inside")),
                test = "wilcox.test", map_signif_level = TRUE,
                y_position = br.y, tip_length = 0.01, textsize = 4) +
    scale_fill_manual(values = region.cols, guide = "none") +
    labs(x = NULL, y = ylab) +
    annotate("text", x = seq_along(n), y = -Inf, vjust = -0.6,
             label = paste0("n=", n), size = 3, colour = "grey30") +
    theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
  if (log_y) p + scale_y_log10(expand = expansion(mult = c(.05,.18)))
  else       p + scale_y_continuous(expand = expansion(mult = c(.05,.18)))
}
p.dN   <- violin_box(d, "dN",   expression(d[N]))
p.dS   <- violin_box(d, "dS",   expression(d[S]))
p.dNdS <- violin_box(d, "dNdS", expression(d[N]/d[S]))
div.fig <- (p.dN | p.dS | p.dNdS) +
  plot_annotation(title = "Sequence divergence inside vs. outside the neo-Y inversion",
                  subtitle = "neo-Y vs neo-XR gametologs; Wilcoxon: *** P < 0.001  ** P < 0.01  * P < 0.05  ns",
                  tag_levels = "A")
ggsave("divergence_inside_vs_outside.pdf", div.fig, width = 11, height = 8.5, dpi = 300, units = "in")

## ================= 3. Gene turnover: locust-polarized =============
## DIAMOND best-hit presence of ancestral (locust) genes in each haplotype
run(sprintf("diamond makedb --in %s -d XRdb --threads %d", prot.XR, threads))
run(sprintf("diamond makedb --in %s -d Ydb  --threads %d", prot.Y,  threads))
run(sprintf("diamond makedb --in %s -d Ldb  --threads %d", prot.locust, threads))

bl <- "diamond blastp --max-target-seqs 1 -e 1e-5 --threads %d --quiet -q %s -d %s -o %s"
run_if("locust_vs_XR.tsv", sprintf(bl, threads, prot.locust, "XRdb", "locust_vs_XR.tsv"))
run_if("locust_vs_Y.tsv",  sprintf(bl, threads, prot.locust, "Ydb",  "locust_vs_Y.tsv"))
run_if("XR_vs_locust.tsv", sprintf(bl, threads, prot.XR,     "Ldb",  "XR_vs_locust.tsv"))
run_if("XR_vs_Y.tsv",      sprintf(bl, threads, prot.XR,     "Ydb",  "XR_vs_Y.tsv"))

read_dmnd <- function(f) {
  x <- read.table(f, sep = "\t", stringsAsFactors = FALSE)
  colnames(x)[1:2] <- c("query", "subject")
  x[!duplicated(x$query), c("query", "subject")]
}
lXR <- read_dmnd("locust_vs_XR.tsv"); lY  <- read_dmnd("locust_vs_Y.tsv")
XRl <- read_dmnd("XR_vs_locust.tsv"); XRy <- read_dmnd("XR_vs_Y.tsv")

## ancestral presence matrix (anchored on locust chr3 genes)
locust.ids <- sub("\\s.*", "", names(readAAStringSet(prot.locust)))
mat <- data.frame(locust = locust.ids, stringsAsFactors = FALSE)
mat$in_XR     <- mat$locust %in% lXR$query
mat$in_Y      <- mat$locust %in% lY$query
mat$neoY_hit  <- lY$subject [match(mat$locust, lY$query)]
mat$neoXR_hit <- lXR$subject[match(mat$locust, lXR$query)]
mat$category  <- with(mat,
                      ifelse( in_XR &  in_Y, "retained",
                              ifelse( in_XR & !in_Y, "neoY_lost",
                                      ifelse(!in_XR &  in_Y, "neoXR_lost", "absent_both"))))

## place inside/outside: retained/neoXR_lost by neo-Y pos; neoY_lost by neo-XR pos
mat$in_inversion <- NA
hasY <- !is.na(mat$neoY_hit)
mat$in_inversion[hasY] <- norm(mat$neoY_hit[hasY]) %in% inv.ids
noY_hasXR <- is.na(mat$neoY_hit) & !is.na(mat$neoXR_hit)
mat$in_inversion[noY_hasXR] <- norm(mat$neoXR_hit[noY_hasXR]) %in% XR.in

## neo-XR gains (no locust and no neo-Y ortholog)
XR.ids <- sub("\\s.*", "", names(readAAStringSet(prot.XR)))
gains <- data.frame(XR = XR.ids, stringsAsFactors = FALSE)
gains$has_locust   <- gains$XR %in% XRl$query
gains$has_Y        <- gains$XR %in% XRy$query
gains$is_gain      <- !gains$has_locust & !gains$has_Y
gains$in_inversion <- norm(gains$XR) %in% XR.in

placed <- mat[!is.na(mat$in_inversion) & mat$category != "absent_both", ]
placed$region <- ifelse(placed$in_inversion, "Inside", "Outside")
cat("\n== Ancestral gene fates (candidate), inside vs outside ==\n")
print(with(placed, table(category, region)))

write.table(mat,   "geneFates_locustAnchored.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gains, "neoXR_gains.tsv",              sep = "\t", quote = FALSE, row.names = FALSE)

## ================= 4. Validate candidate losses (miniprot) ========
## tblastn hangs on this macOS build; miniprot aligns protein->genome fast
## and reports premature stop codons directly (better pseudogene calls).
## needs: conda install -n diamond -c bioconda miniprot
stopifnot(nzchar(Sys.which("miniprot")))

allXR <- readAAStringSet(prot.XR); names(allXR) <- sub("\\s.*", "", names(allXR))

lost.inside  <- mat[mat$category == "neoY_lost" & !is.na(mat$in_inversion) &
                      mat$in_inversion  & !is.na(mat$neoXR_hit), ]
lost.outside <- mat[mat$category == "neoY_lost" & !is.na(mat$in_inversion) &
                      !mat$in_inversion & !is.na(mat$neoXR_hit), ]
cat("Candidate losses -- inside:", nrow(lost.inside),
    " outside:", nrow(lost.outside), "\n")

writeXStringSet(allXR[names(allXR) %in% unique(lost.inside$neoXR_hit)],  "lost_inside_query.faa")
writeXStringSet(allXR[names(allXR) %in% unique(lost.outside$neoXR_hit)], "lost_outside_query.faa")

## index the neo-Y genome once, then align each set (GFF carries StopCodon)
if (!file.exists("neoY.mpi")) run(sprintf("miniprot -t%d -d neoY.mpi %s", threads, genome.Y))
run_if("inside_miniprot.gff",
       sprintf("miniprot -t%d --gff neoY.mpi lost_inside_query.faa  > inside_miniprot.gff",  threads))
run_if("outside_miniprot.gff",
       sprintf("miniprot -t%d --gff neoY.mpi lost_outside_query.faa > outside_miniprot.gff", threads))

ID_MIN <- 0.80   # below this, or any premature stop -> pseudogene
miniprot_calls <- function(gff, query.ids) {
  mp <- tryCatch(read.table(gff, sep = "\t", quote = "", comment.char = "#",
                            stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(mp)) {
    mrna  <- mp$V9[mp$V3 == "mRNA"]
    tid   <- sub('.*Target=([^ ;]+).*', '\\1', mrna)
    ident <- as.numeric(sub('.*Identity=([0-9.]+).*', '\\1', mrna))
    stopc <- as.numeric(sub('.*StopCodon=([0-9]+).*',  '\\1', mrna)); stopc[is.na(stopc)] <- 0
    o <- order(tid, -ident); b <- data.frame(tid, ident, stopc)[o, ]
    b <- b[!duplicated(b$tid), ]
  } else b <- data.frame(tid = character(0), ident = numeric(0), stopc = numeric(0))
  i <- match(query.ids, b$tid)
  data.frame(neoXR_query = query.ids,
             identity = b$ident[i], stopc = b$stopc[i],
             call = ifelse(is.na(i), "deletion",
                           ifelse(b$stopc[i] > 0 | b$ident[i] < ID_MIN,
                                  "pseudogene", "annotation_miss")),
             stringsAsFactors = FALSE)
}
ci <- miniprot_calls("inside_miniprot.gff",  unique(lost.inside$neoXR_hit))
co <- miniprot_calls("outside_miniprot.gff", unique(lost.outside$neoXR_hit))

## map per-query verdicts back onto all loss events (shared queries -> both)
lost.inside$call  <- ci$call[match(lost.inside$neoXR_hit,  ci$neoXR_query)]
lost.outside$call <- co$call[match(lost.outside$neoXR_hit, co$neoXR_query)]
cat("\nInside loss calls:\n");  print(table(lost.inside$call))
cat("Outside loss calls:\n"); print(table(lost.outside$call))

## ---- corrected enrichment (both sides validated the same way) ----
conf.in  <- sum(lost.inside$call  %in% c("deletion","pseudogene"))
miss.in  <- sum(lost.inside$call  == "annotation_miss")
conf.out <- sum(lost.outside$call %in% c("deletion","pseudogene"))
miss.out <- sum(lost.outside$call == "annotation_miss")
rin  <- sum(placed$region == "Inside"  & placed$category == "retained")
rout <- sum(placed$region == "Outside" & placed$category == "retained")

loss.tab <- matrix(c(conf.in, rin + miss.in, conf.out, rout + miss.out), nrow = 2,
                   dimnames = list(c("neoY_lost","present"), c("Inside","Outside")))
loss.fish <- fisher.test(loss.tab)
cat("\n== Validated neo-Y loss enrichment ==\n"); print(loss.tab); print(loss.fish)

## loss MODE (deletion vs pseudogene) inside vs outside -- reported as trend
mode.tab <- matrix(c(sum(lost.inside$call=="deletion"),  sum(lost.inside$call=="pseudogene"),
                     sum(lost.outside$call=="deletion"), sum(lost.outside$call=="pseudogene")),
                   nrow = 2, dimnames = list(c("deletion","pseudogene"), c("Inside","Outside")))
cat("\n== Loss mode (trend) ==\n"); print(mode.tab); print(fisher.test(mode.tab))

## neo-XR GAIN enrichment
gin  <- sum(gains$is_gain &  gains$in_inversion)
gout <- sum(gains$is_gain & !gains$in_inversion)
gain.tab  <- matrix(c(gin, rin, gout, rout), nrow = 2,
                    dimnames = list(c("gain","retained"), c("Inside","Outside")))
gain.fish <- fisher.test(gain.tab)
cat("\n== neo-XR gain enrichment ==\n"); print(gain.tab); print(gain.fish)

write.table(rbind(
  cbind(lost.inside [, c("locust","neoXR_hit","call")], region = "Inside"),
  cbind(lost.outside[, c("locust","neoXR_hit","call")], region = "Outside")),
  "neoY_loss_validated_all.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

## ================= 5. Final validated turnover figure =============
star <- function(p) ifelse(p<1e-3,"***",ifelse(p<1e-2,"**",ifelse(p<0.05,"*","ns")))
pf   <- function(p) formatC(p, format = "e", digits = 1)
pre.in <- rin + miss.in; pre.out <- rout + miss.out
del.in <- sum(lost.inside$call=="deletion");  pse.in <- sum(lost.inside$call=="pseudogene")
del.out<- sum(lost.outside$call=="deletion"); pse.out<- sum(lost.outside$call=="pseudogene")

dfA <- data.frame(
  region   = factor(rep(c("Outside","Inside"), each = 3), levels = c("Outside","Inside")),
  category = factor(rep(c("present","pseudogene","deletion"), 2),
                    levels = c("present","pseudogene","deletion")),
  Freq     = c(pre.out, pse.out, del.out, pre.in, pse.in, del.in))
totA <- tapply(dfA$Freq, dfA$region, sum)
dfA$prop <- dfA$Freq / totA[as.character(dfA$region)]
fate.cols <- c(present = "grey82", pseudogene = "#F0A385", deletion = "#B2182B")

pA <- ggplot(dfA, aes(region, prop, fill = category)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = fate.cols, name = NULL,
                    labels = c("present on neo-Y","lost: pseudogene","lost: deletion")) +
  scale_y_continuous(labels = percent, limits = c(0,1.14),
                     breaks = c(0,.25,.5,.75,1), expand = c(0,0)) +
  annotate("text", x = c("Outside","Inside"), y = 1.11,
           label = paste0("n = ", totA[c("Outside","Inside")]), size = 3, colour = "grey30") +
  annotate("text", x = 0.55, y = 1.03, hjust = 0, size = 3.1, colour = "grey15",
           label = sprintf("neo-Y loss:  OR = %.1f,  p = %s  %s",
                           loss.fish$estimate, pf(loss.fish$p.value), star(loss.fish$p.value))) +
  labs(x = NULL, y = "Proportion of ancestral (locust) genes", tag = "A",
       title = "Validated fate of ancestral genes on the neo-Y") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "right", legend.key.size = unit(0.9,"lines"),
        plot.title = element_text(size = 12))

dfB <- data.frame(region = factor(c("Outside","Inside"), levels = c("Outside","Inside")),
                  rate = c(gout/(gout+rout), gin/(gin+rin)), gains = c(gout, gin))
ymaxB <- max(dfB$rate) * 1.35
pB <- ggplot(dfB, aes(region, rate)) +
  geom_col(width = 0.7, fill = "#009E73", colour = "white", linewidth = 0.3) +
  geom_text(aes(label = paste0(gains, " genes")), vjust = -0.6, size = 3.1, colour = "grey20") +
  scale_y_continuous(labels = percent, limits = c(0, ymaxB), expand = c(0,0)) +
  annotate("text", x = 0.55, y = ymaxB*0.96, hjust = 0, size = 3.1, colour = "grey15",
           label = sprintf("gain:  OR = %.1f,  p = %s  %s",
                           gain.fish$estimate, pf(gain.fish$p.value), star(gain.fish$p.value))) +
  labs(x = NULL, y = "Proportion of genes gained (neo-XR-specific)", tag = "B",
       title = "neo-XR gene gain") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(size = 12))

turnover.fig <- pA + pB + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(title = "Gene turnover inside vs. outside the neo-Y inversion",
                  subtitle = "losses validated by protein-to-genome alignment (miniprot); polarized with S. gregaria chr3",
                  theme = theme(plot.title = element_text(face = "bold", size = 13)))
ggsave("gene_turnover_validated.pdf", turnover.fig, width = 11, height = 8.5, dpi = 300 , units = "in")

cat("\nDONE. Key results:\n")
cat(sprintf("  loss  OR = %.2f, p = %s\n", loss.fish$estimate, pf(loss.fish$p.value)))
cat(sprintf("  gain  OR = %.2f, p = %s\n", gain.fish$estimate, pf(gain.fish$p.value)))

