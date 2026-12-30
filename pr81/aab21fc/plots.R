# Run from each checkout with Rscript ../assets/plots.R before (or src)
source("../assets/load.R")
id <- commandArgs(TRUE)[1]
s <- readLines("inst/extdata/seedSample.fa")
rna <- setNames(s[seq(2,length(s),2)],paste0("let-7",letters[1:6]))
p <- ggmsa(rna,font=NULL,color="Chemistry_NT",seq_name=FALSE)
dna <- c(ref="ACGTACGTACGTA",sample="A-GTNCGTA-GTR",partial="--GTACGTACG--")
aa <- c(ref="MKVL*FGH",sample="MKVLGFGH",partial="MKILGF*H")
plots <- list(p + facet_msa(11) + geom_seed("GAGGUAG",TRUE),
              p + facet_msa(11) + geom_GC(),
              ggmsa(dna,start=2,color="Chemistry_NT",seq_name=FALSE) +
                facet_msa(6) + geom_seed("GTACGT"),
              ggmsa(aa,seq_name=FALSE))
out <- lapply(plots, function(q) {
    q <- q + theme(axis.text.y=element_blank(),axis.text.x=element_text(size=8),
                   panel.spacing.y=unit(0.12,"in"))
    b <- ggplot_build(q)
    list(g=ggplotGrob(q), widths=vapply(b$layout$panel_params,function(pp)diff(pp$x.range),numeric(1)),
         cells=nrow(b$data[[1]]))
})
print(lapply(out,function(x)x[-1]))
saveRDS(out,paste0("../",id,".rds"))
