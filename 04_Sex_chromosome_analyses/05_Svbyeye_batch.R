## ============================================================
## SVbyEye batch workflow -- one function, four PAF files
##   1) hapY scaffold3 (neo-Y)   vs chr_neo-X ref (single pair)
##   2) hapX scaffolds3 (XR arm) vs chr_neo-X ref (single pair)
##   3) hapX scaffold3 (XR arm)  vs hapY scaffold3 (neo-Y)  (single pair)
##   4) hapY scaffold3 (neo-Y)   vs hapX scaffold3 (XR+XL)  (single pair)
##
## Generalizations vs the single-file script:
##   * region window is derived from each file's own t.start range
##   * binning (`binsize`) is skipped whenever target coords exceed 2^31
##     (Bioconductor integer-range limit, ~2.147 Gb)
##   * the use.ava option is available for genuine multi-sequence files;
##     all four here are single pairs, so plotMiro is used throughout.
## ============================================================

## --- Setup -------------------------------------------------
if (!requireNamespace("SVbyEye", quietly = TRUE)) {
  if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
  devtools::install_github("daewoooo/SVbyEye", branch = "master")
}
library(SVbyEye)

## Directionality palette.
## green/grey:  c("-" = "#009E73", "+" = "grey")
## vermillion/blue (colorblind-safe high contrast) is active below:
#dir.palette <- c("-" = "#009E73", "+" = "grey")
dir.palette <- c("-" = "#D55E00", "+" = "#0072B2")

INT_MAX <- 2^31   # Bioconductor integer-range ceiling (~2.147 Gb)

## Helper: plotMiro/plotAVA have no alpha argument, so make the alignment
## ribbons opaque after the fact (bump alpha of every layer that has one).
solidify <- function(p, alpha = 1) {
  for (i in seq_along(p$layers)) {
    if (!is.null(p$layers[[i]]$aes_params$alpha)) {
      p$layers[[i]]$aes_params$alpha <- alpha
    }
  }
  p
}

## Helper: save as vector PDF. Uses cairo_pdf for clean transparency and
## font embedding; falls back to the base pdf device if cairo isn't
## compiled into this R build.
save_pdf <- function(file, plot, width, height) {
  dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(filename = file, plot = plot,
                  width = width, height = height, device = dev)
}

## Helper: swap query <-> target so the other sequence ends up on top.
## Pass the result to run_svbyeye()/plotMiro() as usual.
swap_qt <- function(paf) {
  out <- paf
  out$q.name  <- paf$t.name;  out$t.name  <- paf$q.name
  out$q.len   <- paf$t.len;   out$t.len   <- paf$q.len
  out$q.start <- paf$t.start; out$t.start <- paf$q.start
  out$q.end   <- paf$t.end;   out$t.end   <- paf$q.end
  out  # strand/identity are symmetric; cg is left as-is (unused by overviews)
}

## --- The pipeline, parameterized ---------------------------
## paf.file    : path to the .paf
## out.prefix  : prefix for the saved PDFs
## by          : downsample step for the overview (keep every `by`-th aln)
## use.ava     : TRUE -> plotAVA (multi-sequence), FALSE -> plotMiro (pair)
## region      : c(start, end) in bp for the zoom, or NULL to auto-derive
run_svbyeye <- function(paf.file, out.prefix, by = 5,
                        use.ava = FALSE, region = NULL,
                        swap = FALSE, rename = NULL, palette = dir.palette) {
  
  message("\n==== ", basename(paf.file), " ====")
  if (!file.exists(paf.file)) {
    warning("File not found, skipping: ", paf.file); return(invisible(NULL))
  }
  
  paf <- readPaf(paf.file, include.paf.tags = TRUE, restrict.paf.tags = "cg")
  if (swap) paf <- swap_qt(paf)   # put the query sequence on TOP instead of the target
  if (!is.null(rename)) {         # relabel the sequence names shown on the tracks
    relab <- function(x) { i <- x %in% names(rename); x[i] <- rename[x[i]]; x }
    paf$q.name <- relab(paf$q.name); paf$t.name <- relab(paf$t.name)
  }
  
  ## --- inspect ---
  cat("Total alignments:", nrow(paf), "\n")
  print(range(paf$t.start))
  print(table(paf$strand))
  cat("Query sequences:\n");  print(table(paf$q.name))
  cat("Target sequences:\n"); print(table(paf$t.name))
  n.q <- length(unique(paf$q.name)); n.t <- length(unique(paf$t.name))
  if ((n.q > 1 || n.t > 1) && !use.ava) {
    message(">> Multiple sequences detected (", n.q, " query, ", n.t,
            " target). plotMiro is pairwise; consider use.ava = TRUE.")
  }
  
  ## --- whole-thing overview (downsampled, opaque, Mbp axis) ---
  ov <- paf[seq(1, nrow(paf), by = by), ]
  cat("Overview alignments:", nrow(ov), "\n")
  
  if (use.ava) {
    p.dir <- solidify(plotAVA(paf.table = ov, color.by = "direction",
                              color.palette = palette))
    p.id  <- solidify(plotAVA(paf.table = ov, color.by = "identity"))
  } else {
    p.dir <- solidify(plotMiro(paf.table = ov, color.by = "direction",
                               color.palette = palette, genomic.scale = "Mbp"))
    p.id  <- solidify(plotMiro(paf.table = ov, color.by = "identity",
                               genomic.scale = "Mbp"))
  }
  save_pdf(paste0(out.prefix, "_overview_direction.pdf"), p.dir,
           width = 14, height = 4.5)
  save_pdf(paste0(out.prefix, "_overview_identity.pdf"),  p.id,
           width = 14, height = 4.5)
  
  ## --- region zoom (only meaningful for a single target pair) ---
  p.reg.dir <- NULL; p.reg.bin <- NULL
  if (!use.ava && n.t == 1) {
    if (is.null(region)) {
      region <- c(min(paf$t.start), min(paf$t.start) + 50e6)  # first 50 Mb of aligned target
    }
    reg <- paf[paf$t.start >= region[1] & paf$t.start < region[2], ]
    cat("Region [", region[1], ",", region[2], ") alignments:", nrow(reg), "\n")
    
    if (nrow(reg) > 0) {
      p.reg.dir <- solidify(plotMiro(paf.table = reg, color.by = "direction",
                                     color.palette = palette, genomic.scale = "Mbp"))
      save_pdf(paste0(out.prefix, "_region_direction.pdf"), p.reg.dir,
               width = 12, height = 4)
      
      ## binned view only if the window stays below the 2^31 ceiling
      if (region[2] < INT_MAX) {
        p.reg.bin <- plotMiro(paf.table = reg, binsize = 1e5, genomic.scale = "Mbp")
        save_pdf(paste0(out.prefix, "_region_binned.pdf"), p.reg.bin,
                 width = 12, height = 4)
      } else {
        message(">> Region exceeds 2^31; skipping binned plot for ", out.prefix)
      }
    } else {
      message(">> No alignments in the chosen region for ", out.prefix,
              " -- adjust `region` to match its t.start range.")
    }
  }
  
  message("Done: ", out.prefix)
  invisible(list(
    overview.dir  = p.dir,
    overview.id   = p.id,
    region.dir    = p.reg.dir,
    region.binned = p.reg.bin,
    paf           = paf
  ))
}

## --- Jobs: one entry per PAF file --------------------------
## Adjust paths for your OS. Tune `by` per file based on alignment count.
## All four are single pairs -> plotMiro (use.ava left at its FALSE default).
desktop <- "~/Desktop/P_dechambrei_assemly_stats/SVbyEye/"
jobs <- list(
  list(paf.file = paste0(desktop, "hapY_scaffold_3neoY_vs_neoX.paf"),
       out.prefix = "NeoXref_vs_HapNeoY", by = 3,
       rename = c("chr_neo-X" = "chr neo-X", "scaffold_3" = "hap neo-Y")),
  
  ## here "scaffold_3" is the hap neo-X (XR), NOT the neo-Y -- relabel accordingly
  list(paf.file = paste0(desktop, "hapX_scaffold_3XR_vs_neoX.paf"),
       out.prefix = "NeoXref_vs_HapXR", by = 3,
       rename = c("chr_neo-X" = "chr neo-X", "scaffold_3" = "hap neo-X (XR)")),
  
  ## hap-vs-hap: swap = TRUE puts scaffold_3 (neo-Y) on TOP, with
  ## hapXR / hapXRXL_scaffold_3 on the bottom.
  list(paf.file = paste0(desktop, "hapX_scaffold_3XR_vs_hapY_scaffold_3neoY.paf"),
       out.prefix = "HapNeoY_vs_HapXR", by = 3, swap = TRUE,
       rename = c("scaffold_3" = "hap neo-Y", "hapXR_scaffold_3" = "hap neo-X (XR)")),
  
  list(paf.file = paste0(desktop, "hapX_scaffold_3XRXL_vs_hapY_scaffold_3neoY.paf"),
       out.prefix = "HapNeoY_vs_HapXRXL", by = 3, swap = TRUE,
       rename = c("scaffold_3" = "hap neo-Y", "hapXRXL_scaffold_3" = "hap neo-X (XR+XL)"))
)   ## <- no trailing comma after the last element

## --- Run them all (one bad file won't stop the rest) -------
## Results are collected into `plots`; AFTER running, view any figure, e.g.:
##   print(plots$HapNeoY_vs_HapXR$overview.dir)
##   print(plots[["HapNeoY_vs_HapXRXL"]]$overview.id)
##   plots$NeoXref_vs_HapXR$region.dir
plots <- list()
for (job in jobs) {
  plots[[job$out.prefix]] <- tryCatch(
    do.call(run_svbyeye, job),
    error = function(e) {
      message("ERROR in ", job$out.prefix, ": ", conditionMessage(e)); NULL
    })
}

## --- Combine the overviews with patchwork ------------------
library(ggplot2)
library(patchwork)
#p_combined <-
#  (plots$NeoXref_vs_HapNeoY$overview.dir  + ggtitle("reference chr neo-X (XR + XL) vs hap neo-Y")     + plots$NeoXref_vs_HapNeoY$overview.id) /
#  (plots$NeoXref_vs_HapXR$overview.dir    + ggtitle("reference chr neo-X (XR + XL) vs hap neo-X (XR)") + plots$NeoXref_vs_HapXR$overview.id) /
#  (plots$HapNeoY_vs_HapXR$overview.dir    + ggtitle("hap neo-Y vs hap neo-X (XR)")           + plots$HapNeoY_vs_HapXR$overview.id) /
#  (plots$HapNeoY_vs_HapXRXL$overview.dir  + ggtitle("hap neo-Y vs hap neo-X (XR + XL)")      + plots$HapNeoY_vs_HapXRXL$overview.id) +
#  plot_layout(guides = "collect") +
#  plot_annotation(tag_levels = "A") &
#  theme(plot.tag = element_text(face = "bold"))
#p_combined

p_combined <- (
  (plots$NeoXref_vs_HapNeoY$overview.dir + ggtitle("reference chr neo-X (XR + XL) vs hap neo-Y")) /
    (plots$NeoXref_vs_HapXR$overview.dir   + ggtitle("reference chr neo-X (XR + XL) vs hap neo-X (XR)")) /
    (plots$HapNeoY_vs_HapXR$overview.dir   + ggtitle("hap neo-Y vs hap neo-X (XR)")) /
    (plots$HapNeoY_vs_HapXRXL$overview.dir + ggtitle("hap neo-Y vs hap neo-X (XR + XL)"))
) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold"))

ggsave("neoXY_alignment_dotplots.pdf", p_combined,
       width = 8.5, height = 11, dpi = 300, units = "in")

##################################################################
### So there's a large inversion at one end of the neo-Y. ###
# Smart cross-check — measuring the same inversion in two independent 
# comparisons is exactly how you confirm its true size rather than 
# trusting one alignment. The catch is that the neo-Y is the query 
# in the ref comparison but, after the swap I applied, it's the target 
# in the neo-Y-vs-neo-XR file — so I can't blindly reuse q.*.
# Turn the block-merge into a reusable function and auto-pick the right axis.
##################################################################

## The  block-merge, generalised to either coordinate axis
inv_blocks <- function(paf, coord = "q", g = 1e6) {
  s <- paste0(coord, ".start"); e <- paste0(coord, ".end")
  inv <- paf[paf$strand == "-", , drop = FALSE]
  if (!nrow(inv)) return(data.frame())
  inv <- inv[order(inv[[s]]), ]
  runmax <- cummax(inv[[e]])
  newblk <- c(TRUE, inv[[s]][-1] > head(runmax, -1) + g)
  inv$.block <- cumsum(newblk)
  b <- do.call(rbind, by(inv, inv$.block, function(d) data.frame(
    start   = min(d[[s]]),
    end     = max(d[[e]]),
    size_Mb = (max(d[[e]]) - min(d[[s]])) / 1e6,
    n_aln   = nrow(d))))
  b[order(-b$size_Mb), ]
}

## which axis holds the neo-Y? (works because you renamed the tracks)
neoY_axis <- function(paf) {
  if      (any(grepl("neo-?Y", paf$q.name, ignore.case = TRUE))) "q"
  else if (any(grepl("neo-?Y", paf$t.name, ignore.case = TRUE))) "t"
  else NA  # names not informative -> set coord manually
}

## Now measure the inversion on the neo-Y in both comparisons, 
## plus on the neo-XR side of the hap-vs-hap file as a third 
## estimate:
ref <- plots$NeoXref_vs_HapNeoY$paf      # neo-Y vs reference neo-X
hap <- plots$HapNeoY_vs_HapXR$paf        # neo-Y vs hap neo-X (XR)

c(ref = neoY_axis(ref), hap = neoY_axis(hap))   # confirm the axes first

## neo-Y span from each comparison
a <- inv_blocks(ref, coord = neoY_axis(ref))
b <- inv_blocks(hap, coord = neoY_axis(hap))

## the partner (neo-XR) span of the same inversion, for triangulation
xr.coord <- if (neoY_axis(hap) == "q") "t" else "q"
b.xr <- inv_blocks(hap, coord = xr.coord)

head(a, 3); head(b, 3); head(b.xr, 3)
# The hap-vs-hap, where the two haplotypes are more similar 
# and align densely, captures it as a single clean block: 61.7 Mb (3,061 alignments). 
# So both land at ~58–62 Mb.

# Confirm by merging the reference fragments with a larger gap:
inv_blocks(ref, coord = "q", g = 5e6)   # 1.9 / 2.9 Mb gaps now merge -> one block
# That nails it. With g = 5e6 the reference comparison collapses to a single block — 60.85 Mb,
# Conclusion: The inversion sizze is ~61 Mb.

## How to read the three top blocks:
# If the neo-Y span from the ref comparison (a[1,]) and from the 
# hap comparison (b[1,]) agree, that's the robust inversion size 
# on the neo-Y — independent alignments converging on the same 
# number means it's real and not a reference artifact. 
# Their start/end should also line up if the same hapY scaffold_3 
# assembly went into both files; if the coordinates are offset, 
# the two runs used different neo-Y orientations/versions and 
# I'd reconcile that first.
# Then compare the neo-Y span (b[1,]) against the neo-XR span of 
# the same block (b.xr[1,]). If they're close, it's a clean reciprocal 
# inversion of one size. If the neo-Y span is meaningfully larger or 
# smaller than the neo-XR span, the inverted segment has gained or 
# lost sequence between the two haplotypes — i.e., it's an inversion 
# plus an indel, and "the proper size" then depends on which haplotype 
# I'm describing.
# If neoY_axis() returns NA, the stored $paf still has the original 
# names (I measured before adding the rename) — in that case set 
# coord by hand after checking unique(hap$q.name) / unique(hap$t.name), 
# where the neo-Y is the one named scaffold_3 (the neo-XR carries the hapXR_ prefix in that file). 
# Keep g = 1e6 consistent across both so I'm comparing like with like; 
# if the block comes out split in one comparison, raise g equally in both.

# Determine the fusion point coordinate.
# The XR/XL fusion is simply where the XR-arm homology ends on the neo-Y
# I have two comparisons against the same neo-Y: 
# - the XR-arm-only haplotype (HapNeoY_vs_HapXR) 
# - and the full-length XR+XL haplotype (HapNeoY_vs_HapXRXL). 
# The XR arm covers one stretch of the neo-Y; 
# XR+XL covers that stretch plus the XL arm. 
# The boundary between them is the fusion — and because both 
# are in neo-Y coordinates, it's directly comparable to the 
# inversion breakpoints (1,094.6–1,156.9 Mb).

## neo-Y coords are the TARGET columns (swap=TRUE put neo-Y on top in these jobs)
xr   <- plots$HapNeoY_vs_HapXR$paf      # XR arm  -> neo-Y
xrxl <- plots$HapNeoY_vs_HapXRXL$paf    # XR+XL   -> neo-Y
unique(xr$t.name)                        # confirm the neo-Y is the target ("hap neo-Y")

## substantial alignments only; take neo-Y midpoints
mid <- function(p, minlen = 1e4) { p <- p[p$aln.len >= minlen, ]; (p$t.start + p$t.end)/2 }
xr.mid <- mid(xr); xrxl.mid <- mid(xrxl)

## 1-Mb bins of the neo-Y covered by XR vs by XR+XL; XL-only = the difference
bin <- 1e6
xr.bins   <- unique(floor(xr.mid  / bin))
xrxl.bins <- unique(floor(xrxl.mid/ bin))
xl.only   <- sort(setdiff(xrxl.bins, xr.bins)) * bin    # neo-Y positions unique to XL

cat("XR arm covers neo-Y :", format(range(xr.mid),   big.mark=","), "\n")
cat("XR+XL covers neo-Y  :", format(range(xrxl.mid), big.mark=","), "\n")
cat("XL-only neo-Y region:", format(range(xl.only),  big.mark=","), "\n")

unique(xr$t.len)     # neo-Y scaffold length -- is it ~1.163 Gb, or longer?
unique(xr$q.len)     # XR-arm haplotype length
unique(xrxl$q.len)   # XR+XL length -- MUST be >> XR, else the XL isn't in this file

xr.ref <- plots$NeoXref_vs_HapXR$paf     # XR arm vs reference neo-X (not swapped: neo-X = target)
unique(xr.ref$t.name)                     # confirm target is the reference neo-X
xrref.mid <- (xr.ref$t.start + xr.ref$t.end)/2
cat("XR arm covers reference neo-X:", format(range(xrref.mid), big.mark=","), "\n")
cat("Reference neo-X total length :", format(unique(xr.ref$t.len), big.mark=","), "\n")

## alignments in the ~7 Mb gap between the inversion end and the XR/XL fusion
gap <- xr[xr$t.start >= 1.1569e9 & xr$t.start < 1.163e9, ]
nrow(gap)                                   # how many alignments sit in the gap
range(c(gap$t.start, gap$t.end))            # neo-Y span they actually cover
table(gap$strand)                           # + = collinear, - = still inverted

## on the XR-arm axis (query here), where does coverage of the neo-Y drop out?
## large jumps in q.start between consecutive alignments = unaligned (inserted) blocks
q <- sort(xr$q.start)
jumps <- data.frame(pos = q[-length(q)], gap = diff(q))
head(jumps[order(-jumps$gap), ], 5)         # the biggest neo-XR-specific (unaligned) blocks

# Which comparison produced the "~75 Mb window with a ~12 Mb internal insertion" — the neo-XR (XR-only) haplotype, or the full-length XR+XL haplotype?
## neo-XR (XR-only) haplotype vs neo-Y: how wide is the homologous window, any big insertion?
r1 <- range(c(plots$HapNeoY_vs_HapXR$paf$q.start,  plots$HapNeoY_vs_HapXR$paf$q.end))
## full-length XR+XL haplotype vs neo-Y: same
r2 <- range(c(plots$HapNeoY_vs_HapXRXL$paf$q.start, plots$HapNeoY_vs_HapXRXL$paf$q.end))
diff(r1)/1e6; diff(r2)/1e6    # which one spans ~75 Mb on the query axis?

