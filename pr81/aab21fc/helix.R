# Run from before and src as Rscript ../assets/helix.R before (or src).
library(Biostrings)
library(R4RNA)
source("../assets/load.R")
aln <- readRNAStringSet("inst/extdata/Rfam/RF03120.fasta")
ss <- readSSfile("inst/extdata/Rfam/RF03120_SS.txt","Vienna")
id <- commandArgs(TRUE)[1]
for (end in c(40, width(aln)[1])) {
  field <- if (end == 40) 20 else 60
  pairs <- ss[ss$j <= end, , drop=FALSE]
  attr(pairs,"length") <- end
  p <- ggmsa(as.character(aln[1:6]), end=end, font=NULL, color="Chemistry_NT",seq_name=FALSE)
  for (q in list(p + geom_helix(pairs) + facet_msa(field),p + facet_msa(field) + geom_helix(pairs))) {
    q <- q + theme(axis.text.y=element_blank(), panel.spacing.y=unit(0.16,"in"))
    b <- ggplot_build(q)
    spans <- vapply(b$layout$panel_params,function(pp)diff(pp$x.range),numeric(1))
    print(spans)
    if (id == "src") stopifnot(all(abs(spans-field)<1e-8),length(spans)==ceiling(end/field))
  }
  if (end==40) saveRDS(list(g=ggplotGrob(q), spans=spans),paste0("../",id,"-arc.rds"))
}
if (id=="src") {
  png("../assets/helix.png",width=12,height=9,units="in",res=300,bg="white")
  grid.newpage()
  grid.rect(gp=gpar(fill="#F2F6F7",col=NA))
  grid.text("RNA    /    Rfam RF03120, columns 1–40",.5,.95,gp=gpar(fontsize=19,col="#123044",fontface="bold"))
  for (i in 1:2) {
    a <- readRDS(paste0("../",c("before","src")[i],"-arc.rds"))
    x <- .25+(i-1)*.5
    grid.text(paste(c("Before","After")[i],"  |  panel widths",paste(round(a$spans,2),collapse=" / ")),x,.88,
              gp=gpar(fontsize=14,fontface="bold",col=c("#99502E","#00685E")[i]))
    pushViewport(viewport(x,.435,width=.475,height=.79))
    grid.rect(gp=gpar(col=NA,fill="white"))
    grid.draw(a$g)
    popViewport()
  }
  dev.off()
}
