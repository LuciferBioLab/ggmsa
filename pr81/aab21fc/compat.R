source("../assets/load.R")
inputs <- list(DNA=c(a="ACGT-N", b="ACGNNT"), RNA=c(a="ACGU-N", b="ACGNNU"),
               protein=c(a="MKAW-X", b="MKLSTY"))
out <- list()
for (kind in names(inputs)) {
    x <- inputs[[kind]]
    col <- if (kind=="protein") "Chemistry_AA" else "Chemistry_NT"
    for (font in c(list(NULL),as.list(names(font_fam)))) {
        for (view in c(FALSE,TRUE)) {
            d <- msa_data(tidy_msa(x,2,6),font=font,color=col,consensus_views=view)
            out[[length(out)+1]] <- list(d, tile_granularity(d), msa2tidy(d))
        }
    }
}
path <- "../reference.rds"
if (commandArgs(TRUE)[1]=="before") saveRDS(out,path) else {
    ref <- readRDS(path)
    ok <- mapply(identical,out,ref)
    print(table(ok))
    if (!all(ok)) print(all.equal(ref[[which(!ok)[1]]],out[[which(!ok)[1]]]))
    stopifnot(all(ok))
}
