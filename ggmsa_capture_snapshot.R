#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: ggmsa_capture_snapshot.R <phase: before|after> <out_rds> <img_prefix>")
}
phase      <- args[1]
out_rds    <- args[2]
img_prefix <- args[3]

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(Biostrings)
  library(bench)
  library(grid)
  pkgload::load_all("/home/antigravity/ggmsa", quiet = TRUE)
})

f_prot <- system.file("extdata", "sample.fasta", package = "ggmsa")
f_nt   <- system.file("extdata", "seedSample.fa", package = "ggmsa")

safe_render_png <- function(plot_expr, path, width = 10, height = 6, dpi = 200) {
  tryCatch({
    p <- force(plot_expr)
    ggsave(path, plot = p, width = width, height = height, dpi = dpi, bg = "white")
    list(ok = TRUE, error = NULL, path = path)
  }, error = function(e) {
    list(ok = FALSE, error = conditionMessage(e), path = NULL)
  })
}

## Helper: extract built x-ranges, residue counts per facet, and gtable panel aspect
inspect_faceted_plot <- function(p) {
  target <- if (inherits(p, "patchwork")) p[[1]] else p
  b <- suppressWarnings(ggplot_build(target))
  gt <- tryCatch(suppressWarnings(ggplotGrob(target)), error = function(e) e)
  if (inherits(gt, "error")) {
    return(list(ok = FALSE, error = conditionMessage(gt)))
  }
  ## Per-panel x.range from layout
  pp <- b$layout$panel_params
  x_spans <- vapply(pp, function(pr) diff(pr$x.range), numeric(1))
  y_spans <- vapply(pp, function(pr) diff(pr$y.range), numeric(1))
  x_mins  <- vapply(pp, function(pr) pr$x.range[1], numeric(1))
  x_maxs  <- vapply(pp, function(pr) pr$x.range[2], numeric(1))

  ## Residue counts per facet from ggmsa_data
  md <- tile_granularity(target$ggmsa_data)
  counts <- as.integer(table(md$facet)) / length(unique(md$name))

  ## Check gtable respect & panel height/width units
  p_idx <- grep("^panel-", gt$layout$name)
  p_rows <- unique(gt$layout$t[p_idx])
  p_cols <- unique(gt$layout$l[p_idx])
  respect <- isTRUE(gt$respect)
  h_num <- as.numeric(gt$heights[p_rows])
  w_num <- as.numeric(gt$widths[p_cols])

  list(
    ok = TRUE,
    coord_class = class(target$coordinates)[1],
    respect = respect,
    panel_height_null = h_num,
    panel_width_null = w_num,
    x_spans = x_spans,
    y_spans = y_spans,
    x_mins = x_mins,
    x_maxs = x_maxs,
    cols_per_facet = counts
  )
}

## 1. Issue #72 exact reprex: S1 = ggmsa(..., 13, 304) + facet_msa(100) + geom_msaBar()
r_s1 <- safe_render_png({
  ggmsa(f_prot, start = 13, end = 304, char_width = 0.5,
        color = "Chemistry_AA", font = "DroidSansMono",
        seq_name = TRUE, border = NA) +
    facet_msa(100) + geom_msaBar()
}, paste0(img_prefix, "_s1_issue72.png"), width = 13.5, height = 7.4, dpi = 220)

p_s1_obj <- ggmsa(f_prot, start = 13, end = 304, char_width = 0.5,
                  color = "Chemistry_AA", font = "DroidSansMono",
                  seq_name = TRUE, border = NA) + facet_msa(100) + geom_msaBar()
geom_s1 <- inspect_faceted_plot(p_s1_obj)

## 2. Prof. Yu's #72 crash reprex: + facet_msa(100) + coord_fixed() + geom_msaBar()
r_s2_after_cf <- safe_render_png({
  ggmsa(f_prot, start = 13, end = 304, char_width = 0.5,
        color = "Chemistry_AA", font = "DroidSansMono",
        seq_name = TRUE, border = NA) +
    facet_msa(100) + coord_fixed() + geom_msaBar()
}, paste0(img_prefix, "_s2_after_coord_fixed.png"), width = 13.5, height = 7.4, dpi = 220)

## 3. Custom ratio BEFORE facet_msa on exact-multiple range (start = 1, end = 120, field = 60)
p_s3_obj <- ggmsa(f_prot, start = 1, end = 120, char_width = 0.55,
                  color = "Chemistry_AA", font = "helvetical",
                  seq_name = TRUE, border = NA) +
  coord_fixed(ratio = 1.8) + facet_msa(60)
r_s3 <- safe_render_png(p_s3_obj, paste0(img_prefix, "_s3_ratio_exact120.png"), width = 10.5, height = 4.5, dpi = 220)
geom_s3 <- inspect_faceted_plot(p_s3_obj)

## 4. Reverse order: geom_msaBar() + facet_msa(50) + geom_seqlogo()
r_s4 <- safe_render_png({
  ggmsa(f_prot, start = 161, end = 250, char_width = 0.55,
        color = "Chemistry_AA", font = "DroidSansMono",
        seq_name = TRUE, border = NA) +
    geom_msaBar() + facet_msa(50) + geom_seqlogo()
}, paste0(img_prefix, "_s4_bar_then_facet_logo.png"), width = 10.5, height = 5.5, dpi = 220)
geom_s4 <- tryCatch({
  p_s4_obj <- ggmsa(f_prot, start = 161, end = 250, char_width = 0.55,
                    color = "Chemistry_AA", font = "DroidSansMono",
                    seq_name = TRUE, border = NA) +
    geom_msaBar() + facet_msa(50) + geom_seqlogo()
  inspect_faceted_plot(p_s4_obj)
}, error = function(e) list(ok = FALSE, error = conditionMessage(e)))

## 5. Performance & memory benchmarks
bench_one <- function(fn, iters = 3L) {
  gc(FALSE)
  bm <- tryCatch(
    bench::mark(fn(), iterations = iters, check = FALSE, memory = TRUE),
    error = function(e) bench::mark(fn(), iterations = iters, check = FALSE, memory = FALSE)
  )
  data.frame(
    median_ms = as.numeric(bm$median) * 1000,
    mem_bytes = if ("mem_alloc" %in% names(bm)) as.numeric(bm$mem_alloc) else NA_real_,
    stringsAsFactors = FALSE
  )
}

set.seed(2026)
aa <- c("A","R","N","D","C","Q","E","G","H","I","L","K","M","F","P","S","T","W","Y","V","-")
make_seqs <- function(n_seq, len) {
  setNames(
    vapply(seq_len(n_seq), function(i) paste(sample(aa, len, replace = TRUE), collapse = ""), character(1)),
    paste0("seq_", seq_len(n_seq))
  )
}

## 5A: msa_data() glyph expansion scaling (1k, 4.1k [sample.fasta], 10k, 20k cells)
t_1k  <- tidy_msa(make_seqs(10, 100))
t_4k  <- tidy_msa(f_prot)
t_10k <- tidy_msa(make_seqs(20, 500))
t_20k <- tidy_msa(make_seqs(20, 1000))

bm_msa <- rbind(
  cbind(bench = "msa_data", cells = nrow(t_1k),  bench_one(function() msa_data(t_1k,  font = "DroidSansMono"), 4L)),
  cbind(bench = "msa_data", cells = nrow(t_4k),  bench_one(function() msa_data(t_4k,  font = "DroidSansMono"), 3L)),
  cbind(bench = "msa_data", cells = nrow(t_10k), bench_one(function() msa_data(t_10k, font = "DroidSansMono"), 2L)),
  cbind(bench = "msa_data", cells = nrow(t_20k), bench_one(function() msa_data(t_20k, font = "DroidSansMono"), 2L))
)

## 5B: tile_granularity() deduplication on expanded glyph data (1k, 4.1k, 10k, 20k cells)
md_1k  <- msa_data(t_1k,  font = "DroidSansMono")
md_4k  <- msa_data(t_4k,  font = "DroidSansMono")
md_10k <- msa_data(t_10k, font = "DroidSansMono")
md_20k <- msa_data(t_20k, font = "DroidSansMono")

bm_tile <- rbind(
  cbind(bench = "tile_granularity", cells = nrow(t_1k),  bench_one(function() tile_granularity(md_1k),  5L)),
  cbind(bench = "tile_granularity", cells = nrow(t_4k),  bench_one(function() tile_granularity(md_4k),  4L)),
  cbind(bench = "tile_granularity", cells = nrow(t_10k), bench_one(function() tile_granularity(md_10k), 3L)),
  cbind(bench = "tile_granularity", cells = nrow(t_20k), bench_one(function() tile_granularity(md_20k), 2L))
)

## 5C: tidy_msa() sub-window slicing (100 residues sliced from L = 500, 2000, 10000, 30000 x 20 seqs)
nt <- c("A", "C", "G", "T", "-")
make_nt_set <- function(n_seq, len) {
  DNAStringSet(setNames(
    vapply(seq_len(n_seq), function(i) paste(sample(nt, len, replace = TRUE), collapse = ""), character(1)),
    paste0("genome_", seq_len(n_seq))
  ))
}
g_500   <- make_nt_set(20, 500)
g_2000  <- make_nt_set(20, 2000)
g_10000 <- make_nt_set(20, 10000)
g_30000 <- make_nt_set(20, 30000)

bm_slice <- rbind(
  cbind(bench = "tidy_msa_slice100", seq_len_L = 500L,   bench_one(function() tidy_msa(g_500,   201, 300), 5L)),
  cbind(bench = "tidy_msa_slice100", seq_len_L = 2000L,  bench_one(function() tidy_msa(g_2000,  801, 900), 4L)),
  cbind(bench = "tidy_msa_slice100", seq_len_L = 10000L, bench_one(function() tidy_msa(g_10000, 4001, 4100), 3L)),
  cbind(bench = "tidy_msa_slice100", seq_len_L = 30000L, bench_one(function() tidy_msa(g_30000, 21501, 21600), 2L))
)

## 5D: End-to-end ggmsa() + facet_msa(100) + geom_msaBar() build on sample.fasta (13..304)
bm_e2e <- cbind(
  bench = "e2e_issue72",
  bench_one(function() {
    p <- ggmsa(f_prot, start = 13, end = 304, char_width = 0.5,
               color = "Chemistry_AA", font = "DroidSansMono",
               seq_name = TRUE, border = NA) + facet_msa(100) + geom_msaBar()
    suppressWarnings(ggplotGrob(p[[1]]))
  }, 3L)
)

snap <- list(
  phase = phase,
  renders = list(s1 = r_s1, s2 = r_s2_after_cf, s3 = r_s3, s4 = r_s4),
  geometry = list(s1 = geom_s1, s3 = geom_s3, s4 = geom_s4),
  benchmarks = list(msa_data = bm_msa, tile_granularity = bm_tile, tidy_slice = bm_slice, e2e = bm_e2e)
)
saveRDS(snap, out_rds)

cat(sprintf("=== [%s] Snapshot saved to %s ===\n", phase, out_rds))
cat("S1 cols_per_facet:", paste(geom_s1$cols_per_facet, collapse = ", "),
    "| x_spans:", paste(round(geom_s1$x_spans, 2), collapse = ", "),
    "| respect:", geom_s1$respect, "| h_null:", paste(round(geom_s1$panel_height_null, 4), collapse = ","), "\n")
cat("S2 (+ facet_msa + coord_fixed + geom_msaBar) ok?:", r_s2_after_cf$ok,
    if (!r_s2_after_cf$ok) paste("ERR:", r_s2_after_cf$error) else "", "\n")
cat("S3 (coord_fixed(1.8) + facet_msa(60) on 1..120) x_spans:", paste(round(geom_s3$x_spans, 2), collapse = ", "),
    "| respect:", geom_s3$respect, "| h_null:", paste(round(geom_s3$panel_height_null, 4), collapse = ","), "\n")
cat("S4 (geom_msaBar + facet_msa(50) + geom_seqlogo) ok?:", r_s4$ok,
    if (!r_s4$ok) paste("ERR:", r_s4$error) else paste("| respect:", geom_s4$respect), "\n")
print(bm_msa)
print(bm_tile)
print(bm_slice)
print(bm_e2e)
