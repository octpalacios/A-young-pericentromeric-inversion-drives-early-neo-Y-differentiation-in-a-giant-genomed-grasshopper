## =========================================================================
## Plot gene and repeat density for ref neo-X, hapneoXR, and hapneoY
## karyoploteR requires coordinates < 2^31, so all coordinates are
## rescaled to kb before building any GRanges objects.
## =========================================================================
setwd("~/Desktop/P_dechambrei_assemly_stats/SVbyEye")

library(karyoploteR)
library(GenomicRanges)
library(data.table)

## ---- 0. Settings ----
# SCALE must be just large enough to bring the largest chromosome under the
# GRanges 32-bit coordinate limit (2^31 - 1 = 2,147,483,647). chr neo-X is
# 2,305,695,246 bp, so SCALE = 2 brings it to ~1.15 billion (safely under).
# IMPORTANT: do NOT use a large SCALE (e.g. 1000/kb) here - individual repeat
# features are often only a few hundred bp long, and rounding their start/end
# to kb units after division inflates their apparent width (a 300 bp repeat
# can round up to a full 1000 bp "unit"). Across millions of small repeat
# annotations this systematically inflates the computed masked fraction
# (observed: ~0.94 computed vs ~0.77 true, from RepeatMasker .tbl). SCALE = 2
# keeps rounding error to at most 2 bp per feature - negligible.
SCALE <- 2

# EDIT THESE: the actual seqid (chromosome name) used inside each GFF3 file
# Check with: grep -v "^#" file.gff3 | cut -f1 | sort -u
SEQID_REFX  <- "chr_neo-X"          # <-- confirm/replace with actual seqid in ref GFF3s
SEQID_XR    <- "hapXR_scaffold_3"
SEQID_Y     <- "scaffold_3"

# EDIT THESE: chromosome lengths in bp (e.g. from `cut -f2 file.fai`)
LEN_REFX <- 2305695246
LEN_XR   <- 1082104761
LEN_Y    <- 1163266536

# Repeat classes to plot and their colors (order = stacking order, bottom to top)
# IMPORTANT: these names must exactly match the "type" (column 3) strings in
# your RMSK GFF3s. Confirm first with:
#   grep -v "^#" RMSK_Pdecref.gff3 | cut -f3 | sort -u
# Common RepeatMasker GFF3 conventions use "Simple_repeat", "Low_complexity",
# "Satellite" (singular) rather than "Simple repeats"/"Low complexity"/
# "Satellites" - if your grep output differs from the names below, rename
# the vector entries (not the colors) to match exactly.
repeat_colours <- c(
  "DNA"            = "#E32017",
  "LINE"           = "#0098D4",
  "LTR"            = "#00782A",
  "PLE"            = "#7156A5",
  "RC"             = "#EE7C0E",
  "Satellites"     = "#9B0056",
  "SINE"           = "#CC79A7",
  "Unknown"        = "#A0A5A9"
)
REPEAT_CLASSES <- names(repeat_colours)

## ---- 1. Build custom genome (scaled) ----
custom.genome <- data.frame(
  chr   = c("chr neo-X", "hap neo-XR", "hap neo-Y"),
  start = 1,
  end   = round(c(LEN_REFX, LEN_XR, LEN_Y) / SCALE)
)
custom.genome <- toGRanges(custom.genome)

## ---- 2. Helper: load a GFF3 with data.table (no 2^31 coordinate limit),
##         keep one seqid, rescale, relabel, then build GRanges ----
load_and_rescale <- function(path, seqid_orig, seqid_new, feature_type = NULL,
                             scale = SCALE) {
  
  # Read raw GFF3 as plain text/tsv. colClasses forces start/end to be read
  # as numeric (double), which safely holds values into the billions -
  # unlike rtracklayer::import(), this never applies a 2^31 integer check.
  dt <- fread(path, header = FALSE, sep = "\t", quote = "",
              col.names = c("seqid","source","type","start","end",
                            "score","strand","phase","attributes"),
              colClasses = c("character","character","character",
                             "numeric","numeric","character",
                             "character","character","character"),
              showProgress = FALSE)
  
  # drop any stray comment/header lines that slipped through
  dt <- dt[!grepl("^#", seqid)]
  
  # keep only rows on the relevant seqid
  dt <- dt[seqid == seqid_orig]
  
  # optionally filter to specific feature type(s), e.g. "gene", or a vector
  # like c("DNA","LINE","LTR") for repeat classes
  if (!is.null(feature_type)) {
    dt <- dt[type %in% feature_type]
  }
  
  if (nrow(dt) == 0) {
    warning(paste("No features found for seqid:", seqid_orig,
                  "in file:", path, "- check seqid name / feature type"))
    return(GRanges())
  }
  
  # rescale coordinates (now safely under 2^31 after dividing by SCALE)
  scaled_start <- pmax(1, round(dt$start / scale))
  scaled_end   <- pmax(scaled_start, round(dt$end / scale))
  
  strand_clean <- ifelse(dt$strand %in% c("+", "-"), dt$strand, "*")
  
  gr <- GRanges(seqnames = seqid_new,
                ranges   = IRanges(start = scaled_start, end = scaled_end),
                strand   = strand_clean,
                type     = dt$type)
  
  gr
}

## ---- 3. Load genes (longest-isoform GFF3s) ----
genes_refX <- load_and_rescale("Pdec_ref_longest.gff3",
                               seqid_orig = SEQID_REFX, seqid_new = "chr neo-X",
                               feature_type = "gene")

genes_XR   <- load_and_rescale("P_dechambrei.hapneoXR.longest_isoform.gff",
                               seqid_orig = SEQID_XR, seqid_new = "hap neo-XR",
                               feature_type = "gene")

genes_Y    <- load_and_rescale("P_dechambrei.hapneoY.longest_isoform.gff",
                               seqid_orig = SEQID_Y, seqid_new = "hap neo-Y",
                               feature_type = "gene")

all.genes <- c(genes_refX, genes_XR, genes_Y)

## ---- 4. Load repeats (RepeatMasker GFF3s) ----
rep_refX <- load_and_rescale("RMSK_Pdecref.gff3",
                             seqid_orig = SEQID_REFX, seqid_new = "chr neo-X",
                             feature_type = REPEAT_CLASSES)

rep_XR   <- load_and_rescale("RMSK_hapneoXR.renamed.gff3",
                             seqid_orig = SEQID_XR, seqid_new = "hap neo-XR",
                             feature_type = REPEAT_CLASSES)

rep_Y    <- load_and_rescale("RMSK_hapneoY.gff3",
                             seqid_orig = SEQID_Y, seqid_new = "hap neo-Y",
                             feature_type = REPEAT_CLASSES)

all.repeats <- c(rep_refX, rep_XR, rep_Y)

## ---- 5a. Window size for density calculations ----
WINDOW_BP <- 1000000   # desired window size in REAL bp (1 Mb)
WINDOW_KB <- round(WINDOW_BP / SCALE)   # converted to scaled units for tileGenome/coverage calls

## ---- 5b. Helper: compute TRUE base-pair coverage fraction per window ----
## kpPlotDensity() counts overlapping FEATURES per window, not bp covered.
## RepeatMasker annotations frequently overlap/nest, so feature-count density
## does not equal % of bases masked. This function merges overlaps first,
## then computes the actual fraction of each window covered by features.
compute_coverage_fraction <- function(gr_features, chrom_name, chrom_length_scaled,
                                      window.size) {
  gr_merged <- reduce(gr_features, ignore.strand = TRUE)  # collapse overlapping intervals
  # regardless of strand - otherwise
  # +/- strand repeats at the same
  # position aren't merged, and
  # coverage() double-counts them,
  # producing fractions > 1
  
  windows <- tileGenome(setNames(chrom_length_scaled, chrom_name),
                        tilewidth = window.size, cut.last.tile.in.chrom = TRUE)
  
  cov <- coverage(gr_merged, width = setNames(chrom_length_scaled, chrom_name))
  
  dens <- binnedAverage(windows, cov, "frac_covered")
  dens
}

## Compute true repeat coverage fraction per chromosome (all classes combined -
## still used for the gene track's counterpart calc, kept for reference/QC)
rep_cov_refX <- compute_coverage_fraction(rep_refX, "chr neo-X",
                                          round(LEN_REFX / SCALE), WINDOW_KB)
rep_cov_XR   <- compute_coverage_fraction(rep_XR, "hap neo-XR",
                                          round(LEN_XR / SCALE), WINDOW_KB)
rep_cov_Y    <- compute_coverage_fraction(rep_Y, "hap neo-Y",
                                          round(LEN_Y / SCALE), WINDOW_KB)

## ---- 5c. Per-class repeat coverage, for the stacked bar plot ----
## IMPORTANT: RepeatMasker annotations frequently overlap ACROSS classes
## (e.g. a nested element inside a larger hit from a different class), so
## computing each class's coverage independently double-counts those bases
## and the stacked total can exceed the true masked fraction. To avoid this,
## each class claims bases in PRIORITY ORDER (the order of REPEAT_CLASSES /
## repeat_colours): once a base is claimed by an earlier class, later classes
## cannot claim it again. This keeps every window's stacked total bounded by
## the actual (RepeatMasker-reported) masked fraction.
compute_class_coverage <- function(gr_features, chrom_name, chrom_length_scaled,
                                   window.size, classes) {
  windows <- tileGenome(setNames(chrom_length_scaled, chrom_name),
                        tilewidth = window.size, cut.last.tile.in.chrom = TRUE)
  out <- as.data.frame(windows)[, c("start", "end")]
  
  used <- GRanges()  # bases already claimed by a higher-priority class
  
  for (cl in classes) {
    gr_cl <- gr_features[gr_features$type == cl]
    if (length(gr_cl) == 0) {
      out[[cl]] <- 0
      next
    }
    gr_cl_merged <- reduce(gr_cl, ignore.strand = TRUE)
    
    # remove any bases already claimed by a higher-priority class
    gr_cl_excl <- if (length(used) > 0) {
      setdiff(gr_cl_merged, used, ignore.strand = TRUE)
    } else {
      gr_cl_merged
    }
    
    used <- reduce(c(used, gr_cl_excl), ignore.strand = TRUE)
    
    cov <- coverage(gr_cl_excl, width = setNames(chrom_length_scaled, chrom_name))
    dens <- binnedAverage(windows, cov, "frac")
    out[[cl]] <- dens$frac
  }
  out
}

class_cov_refX <- compute_class_coverage(rep_refX, "chr neo-X",
                                         round(LEN_REFX / SCALE), WINDOW_KB, REPEAT_CLASSES)
class_cov_XR   <- compute_class_coverage(rep_XR, "hap neo-XR",
                                         round(LEN_XR / SCALE), WINDOW_KB, REPEAT_CLASSES)
class_cov_Y    <- compute_class_coverage(rep_Y, "hap neo-Y",
                                         round(LEN_Y / SCALE), WINDOW_KB, REPEAT_CLASSES)

## ---- Validation: genome-wide masked % should now match RepeatMasker's .tbl ----
## e.g. for hap neo-Y, RepeatMasker reported 76.70% masked genome-wide.
## Compare that to the mean stacked total across all windows here.
check_total <- function(class_cov_df, classes, label) {
  window_totals <- rowSums(class_cov_df[, classes])
  cat(label, "- max window total:", round(max(window_totals), 3),
      "| genome-wide mean:", round(mean(window_totals), 4), "\n")
}
check_total(class_cov_refX, REPEAT_CLASSES, "chr neo-X")
check_total(class_cov_XR,   REPEAT_CLASSES, "hap neo-XR (expect ~0.7685 per RepeatMasker .tbl)")
check_total(class_cov_Y,    REPEAT_CLASSES, "hap neo-Y  (expect ~0.767 per RepeatMasker .tbl)")

all.repeats.cov <- c(rep_cov_refX, rep_cov_XR, rep_cov_Y)

## Same treatment for genes, for consistency (optional but recommended -
## gene density as feature COUNT is common in the literature, but if you
## want % of bases covered by gene models instead, use this too)
gene_cov_refX <- compute_coverage_fraction(genes_refX, "chr neo-X",
                                           round(LEN_REFX / SCALE), WINDOW_KB)
gene_cov_XR   <- compute_coverage_fraction(genes_XR, "hap neo-XR",
                                           round(LEN_XR / SCALE), WINDOW_KB)
gene_cov_Y    <- compute_coverage_fraction(genes_Y, "hap neo-Y",
                                           round(LEN_Y / SCALE), WINDOW_KB)

all.genes.cov <- c(gene_cov_refX, gene_cov_XR, gene_cov_Y)

## ---- 5c. Plot (ggplot2, using facet_grid space="free_x" for true
##             length-proportional panel widths - this is the standard,
##             well-supported way to do this and avoids the base-R
##             layout()/par() conflicts karyoploteR ran into) ----
library(ggplot2)
library(dplyr)
library(tidyr)

chrom_order <- c("chr neo-X", "hap neo-XR", "hap neo-Y")

## Convert a gene coverage GRanges (scaled coords) to a plain data frame in
## real Mb, tagged with chromosome and track
gene_to_df <- function(gr, chrom_name) {
  data.frame(chrom = chrom_name,
             start_mb = start(gr) * SCALE / 1e6,
             end_mb   = end(gr)   * SCALE / 1e6,
             value    = gr$frac_covered)
}

gene_df <- bind_rows(
  gene_to_df(gene_cov_refX, "chr neo-X"),
  gene_to_df(gene_cov_XR,   "hap neo-XR"),
  gene_to_df(gene_cov_Y,    "hap neo-Y")
)
gene_df$mid_mb <- (gene_df$start_mb + gene_df$end_mb) / 2
gene_df$track  <- "Gene density"
gene_df$chrom  <- factor(gene_df$chrom, levels = chrom_order)

## Convert a class-coverage data frame (scaled coords, one column per class)
## to long format in real Mb
class_to_df <- function(df, chrom_name, classes) {
  df %>%
    mutate(chrom = chrom_name,
           start_mb = start * SCALE / 1e6,
           end_mb   = end   * SCALE / 1e6) %>%
    select(chrom, start_mb, end_mb, all_of(classes)) %>%
    pivot_longer(cols = all_of(classes), names_to = "component", values_to = "value")
}

repeat_df <- bind_rows(
  class_to_df(class_cov_refX, "chr neo-X", REPEAT_CLASSES),
  class_to_df(class_cov_XR,   "hap neo-XR", REPEAT_CLASSES),
  class_to_df(class_cov_Y,    "hap neo-Y", REPEAT_CLASSES)
)
repeat_df$mid_mb <- (repeat_df$start_mb + repeat_df$end_mb) / 2
repeat_df$track  <- "Repeat density"
repeat_df$chrom  <- factor(repeat_df$chrom, levels = chrom_order)
repeat_df$component <- factor(repeat_df$component, levels = REPEAT_CLASSES)

bar_width_mb <- WINDOW_BP / 1e6   # window size in Mb, for geom_col width

p <- ggplot() +
  geom_col(data = gene_df, aes(x = mid_mb, y = value),
           fill = "#2166AC", width = bar_width_mb) +
  geom_col(data = repeat_df, aes(x = mid_mb, y = value, fill = component),
           width = bar_width_mb) +
  facet_grid(rows = vars(chrom, track), scales = "free_x", space = "free_x",
             switch = "y") +
  scale_fill_manual(values = repeat_colours, name = "Repeat class") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Position (Mb)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    strip.text.y.left  = element_text(angle = 0, hjust = 1),
    strip.placement    = "outside",
    panel.spacing.y    = unit(0.6, "lines"),
    legend.position    = "bottom"
  )

print(p)

#ggsave("neoXY_gene_repeat_density_ggplot.png", p, width = 12, height = 7, dpi = 300)

## ---- 5d. Alternative: mirrored layout, one row per chromosome ----
## Gene density plotted upward (0 to 1), repeat density plotted downward
## (0 to -1) from a shared baseline, with a grey ideogram bar at the
## baseline - visually closer to the karyoploteR style, but compressed to
## one row per chromosome instead of two.
chrom_lengths_mb <- data.frame(
  chrom = factor(chrom_order, levels = chrom_order),
  end_mb = c(LEN_REFX, LEN_XR, LEN_Y) / 1e6
)

gene_df_mirror   <- gene_df
gene_df_mirror$value_plot <- gene_df_mirror$value        # unchanged, plots upward

repeat_df_mirror <- repeat_df
repeat_df_mirror$value_plot <- -repeat_df_mirror$value   # negated, plots downward

IDEOGRAM_HALF_HEIGHT <- 0.04   # thickness of the grey ideogram bar

p2 <- ggplot() +
  geom_col(data = gene_df_mirror, aes(x = mid_mb, y = value_plot),
           fill = "#2166AC", width = bar_width_mb) +
  geom_col(data = repeat_df_mirror, aes(x = mid_mb, y = value_plot, fill = component),
           width = bar_width_mb) +
  geom_rect(data = chrom_lengths_mb,
            aes(xmin = 0, xmax = end_mb,
                ymin = -IDEOGRAM_HALF_HEIGHT, ymax = IDEOGRAM_HALF_HEIGHT),
            fill = "grey60", colour = "grey30", linewidth = 0.2) +
  facet_grid(rows = vars(chrom), scales = "free_x", space = "free_x",
             switch = "y") +
  scale_fill_manual(values = repeat_colours, name = "Repeat class") +
  scale_y_continuous(limits = c(-1, 1),
                     breaks = c(-1, -0.5, 0, 0.5, 1),
                     labels = c("1", "0.5", "0", "0.5", "1")) +
  labs(x = "Position (Mb)", y = "Repeat density        Gene density") +
  theme_minimal(base_size = 11) +
  theme(
    strip.text.y.left  = element_text(angle = 0, hjust = 1),
    strip.placement    = "outside",
    panel.spacing.y    = unit(0.8, "lines"),
    legend.position    = "bottom"
  )

panel_labels <- data.frame(chrom = factor(chrom_order, levels = chrom_order),
                           label = LETTERS[seq_along(chrom_order)])

p2 <- p2 +
  geom_text(data = panel_labels, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.4, vjust = 1.3, fontface = "bold", size = 5.5,
            inherit.aes = FALSE)

print(p2)

ggsave("neoXY_gene_repeat_density_mirrored.pdf", p2, width = 11, 
       height = 8.5, dpi = 300 , units = "in")

## ---- 7. Reference autosome repeat content vs hap neo-XR / hap neo-Y ----
## EDIT: path to the reference assembly's .fai (samtools faidx ref.fasta)
REF_FAI_PATH <- "out_JBAT.FINAL.reordered.renamed.fa.masked.fai"

# Chromosome-scale threshold (Mb) - excludes small unplaced/unscaffolded
# fragments from the "autosome" set, keeping only the ~10 chromosome-level
# autosomal scaffolds. Adjust if your smallest true autosome is < this.
MIN_CHROM_LEN_MB <- 50

fai <- fread(REF_FAI_PATH, header = FALSE,
             col.names = c("seqid", "length", "offset", "linebases", "linewidth"))

# fread returns very large integers (billions, like your chromosome lengths)
# as class "integer64" (bit64 package) regardless of colClasses - and
# integer64 mixed with ordinary numeric comparisons inside a single `&`
# filter expression can silently produce wrong/empty results. Force a plain
# double conversion explicitly to avoid this (safe here: values are ~1e9,
# far below integer64's precision-loss threshold of ~9e15).
fai$length <- as.numeric(fai$length)

cat("class(fai$length):", class(fai$length), "\n")
cat("Any NA in fai$length:", any(is.na(fai$length)), "\n")
print(head(fai))

autosome_ids <- fai$seqid[fai$seqid != SEQID_REFX & fai$length >= MIN_CHROM_LEN_MB * 1e6]
autosome_lengths <- setNames(fai$length[match(autosome_ids, fai$seqid)], autosome_ids)

cat("Autosome scaffolds identified (excluding", SEQID_REFX, "):\n")
print(autosome_lengths)

## Per-autosome: load repeats, compute total masked bp and per-window fraction
autosome_masked_bp <- 0
autosome_total_bp  <- sum(autosome_lengths)
autosome_window_fracs <- c()   # pooled 1 Mb window fractions, for the Wilcoxon test

n_found <- 0
for (s in autosome_ids) {
  rep_s <- load_and_rescale("RMSK_Pdecref.gff3",
                            seqid_orig = s, seqid_new = s,
                            feature_type = REPEAT_CLASSES)
  if (length(rep_s) == 0) {
    warning(paste("No repeat features found for autosome seqid:", s,
                  "- check this seqid exists with this exact spelling in RMSK_Pdecref.gff3"))
    next
  }
  n_found <- n_found + 1
  
  s_len_scaled <- round(autosome_lengths[[s]] / SCALE)
  
  # total masked bp for this scaffold (merged, strand-agnostic)
  merged_s <- reduce(rep_s, ignore.strand = TRUE)
  masked_bp_s <- sum(width(merged_s)) * SCALE   # back-convert to real bp
  autosome_masked_bp <- autosome_masked_bp + masked_bp_s
  
  # per-window fraction, for the distribution-level test
  cov_s <- compute_coverage_fraction(rep_s, s, s_len_scaled, WINDOW_KB)
  autosome_window_fracs <- c(autosome_window_fracs, cov_s$frac_covered)
}

cat("\nAutosome scaffolds with repeat data found:", n_found, "of", length(autosome_ids), "\n")
cat("Pooled autosome window count:", length(autosome_window_fracs), "\n\n")

if (length(autosome_window_fracs) == 0) {
  stop("autosome_window_fracs is empty - no autosome seqid matched RMSK_Pdecref.gff3. ",
       "Compare `fai$seqid` against `grep -v '^#' RMSK_Pdecref.gff3 | cut -f1 | sort -u` ",
       "to find the naming mismatch before proceeding.")
}

autosome_genome_wide_mean <- autosome_masked_bp / autosome_total_bp

cat("\nReference autosomes (excluding", SEQID_REFX, ") - genome-wide masked fraction:",
    round(autosome_genome_wide_mean, 4), "\n")
cat("(vs hap neo-XR ~0.7685, hap neo-Y ~0.767 per RepeatMasker .tbl)\n\n")

## ---- Statistical comparison: per-window repeat fraction distributions ----
## NOTE: 1 Mb windows along a chromosome are spatially autocorrelated, not
## independent observations - a Wilcoxon test here will readily call small
## differences "significant" due to the large pseudo-sample size. Treat the
## p-value as indicative, and interpret it alongside the actual magnitude of
## the difference in genome-wide means above, not in isolation.
wilcox_XR <- wilcox.test(autosome_window_fracs, rep_cov_XR$frac_covered)
wilcox_Y  <- wilcox.test(autosome_window_fracs, rep_cov_Y$frac_covered)

cat("Autosomes vs hap neo-XR: median diff =",
    round(median(autosome_window_fracs) - median(rep_cov_XR$frac_covered), 4),
    "| Wilcoxon p =", format.pval(wilcox_XR$p.value, digits = 3), "\n")

cat("Autosomes vs hap neo-Y : median diff =",
    round(median(autosome_window_fracs) - median(rep_cov_Y$frac_covered), 4),
    "| Wilcoxon p =", format.pval(wilcox_Y$p.value, digits = 3), "\n")

## ---- 9. Repeat content inside vs outside the neo-Y inversion ----
## Directly tests whether repeat content is elevated specifically within the
## inversion (the alternative explanation raised in the Discussion for why
## no chromosome-wide repeat signal was detected), using the same per-window
## repeat coverage data (rep_cov_Y) already computed for hap neo-Y, split by
## the inversion breakpoints established in the Results section
## (~1,094.6-1,156.9 Mb on the neo-Y haplotype).

# EDIT if breakpoints change: coordinates are in REAL Mb, on neo-Y haplotype
INVERSION_START_MB <- 1094.6
INVERSION_END_MB   <- 1156.9

rep_Y_df <- as.data.frame(rep_cov_Y)   # GRanges -> data.frame (start/end in scaled units)
rep_Y_df$mid_mb <- (rep_Y_df$start + rep_Y_df$end) / 2 * SCALE / 1e6
rep_Y_df$region <- ifelse(rep_Y_df$mid_mb >= INVERSION_START_MB & rep_Y_df$mid_mb <= INVERSION_END_MB,
                          "inside", "outside")

cat("\nWindows classified inside/outside the neo-Y inversion:\n")
print(table(rep_Y_df$region))

inside_fracs  <- rep_Y_df$frac_covered[rep_Y_df$region == "inside"]
outside_fracs <- rep_Y_df$frac_covered[rep_Y_df$region == "outside"]

cat("\nMedian repeat content inside inversion :", round(median(inside_fracs), 4), "\n")
cat("Median repeat content outside inversion:", round(median(outside_fracs), 4), "\n")

## NOTE: same pseudoreplication caveat as the autosome comparison above -
## 1 Mb windows are spatially autocorrelated, so treat the p-value as
## indicative and interpret it alongside the magnitude of the median
## difference, not in isolation.
wilcox_inversion <- wilcox.test(inside_fracs, outside_fracs)
cat("Wilcoxon rank-sum test, inside vs outside inversion: p =",
    format.pval(wilcox_inversion$p.value, digits = 3), "\n")

## Genome-wide (aggregate) masked fraction inside vs outside, for a
## magnitude estimate independent of the per-window test above
merged_Y_all <- reduce(rep_Y, ignore.strand = TRUE)   # all repeat classes, hap neo-Y
merged_Y_df  <- as.data.frame(merged_Y_all)
merged_Y_df$mid_mb <- (merged_Y_df$start + merged_Y_df$end) / 2 * SCALE / 1e6
merged_Y_df$region <- ifelse(merged_Y_df$mid_mb >= INVERSION_START_MB & merged_Y_df$mid_mb <= INVERSION_END_MB,
                             "inside", "outside")

inside_bp  <- sum(merged_Y_df$width[merged_Y_df$region == "inside"]) * SCALE
outside_bp <- sum(merged_Y_df$width[merged_Y_df$region == "outside"]) * SCALE
inside_total_bp  <- (INVERSION_END_MB - INVERSION_START_MB) * 1e6
outside_total_bp <- LEN_Y - inside_total_bp

cat("\nAggregate masked fraction inside inversion :",
    round(inside_bp / inside_total_bp, 4), "\n")
cat("Aggregate masked fraction outside inversion:",
    round(outside_bp / outside_total_bp, 4), "\n")

## Optional: per-class breakdown, to check whether any specific repeat class
## (rather than repeat content overall) differs inside vs outside
class_cov_Y_df <- class_cov_Y
class_cov_Y_df$mid_mb <- (class_cov_Y_df$start + class_cov_Y_df$end) / 2 * SCALE / 1e6
class_cov_Y_df$region <- ifelse(class_cov_Y_df$mid_mb >= INVERSION_START_MB & class_cov_Y_df$mid_mb <= INVERSION_END_MB,
                                "inside", "outside")

cat("\nPer-class median repeat content, inside vs outside inversion:\n")
for (cl in REPEAT_CLASSES) {
  med_in  <- median(class_cov_Y_df[[cl]][class_cov_Y_df$region == "inside"])
  med_out <- median(class_cov_Y_df[[cl]][class_cov_Y_df$region == "outside"])
  p_cl <- wilcox.test(class_cov_Y_df[[cl]][class_cov_Y_df$region == "inside"],
                      class_cov_Y_df[[cl]][class_cov_Y_df$region == "outside"])$p.value
  cat(sprintf("  %-10s inside = %.4f | outside = %.4f | p = %s\n",
              cl, med_in, med_out, format.pval(p_cl, digits = 3)))
}

