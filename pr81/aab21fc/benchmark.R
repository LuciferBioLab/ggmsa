# Run from each checkout with Rscript /path/to/benchmark.R > results.csv
source("../assets/load.R")
set.seed(81)
make_msa <- function(n, w) {
    aa <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
    setNames(replicate(n, paste(sample(aa,w,replace=TRUE),collapse="")),paste0("s",seq_len(n)))
}
x <- make_msa(8, 4000)
td <- tidy_msa(x, 101, 200)
md <- msa_data(td)
results <- bench::mark(
    slice = tidy_msa(x, 101, 200),
    glyph = msa_data(td),
    tile = tile_granularity(md),
    iterations = 7, check = FALSE, filter_gc = FALSE
)
write.csv(data.frame(task=as.character(results$expression),
                     median_ms=as.numeric(results$median)*1000,
                     allocated_MiB=as.numeric(results$mem_alloc)/1024^2),
          row.names=FALSE)
