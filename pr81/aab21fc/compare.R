# Run from assets after plots.R has produced ../before.rds and ../src.rds
library(grid)
library(ggplot2)
library(gtable)
data <- lapply(c("../before.rds","../src.rds"),readRDS)
for (k in 1:2) {
 png(c("rna.png","dna-protein.png")[k],width=12,height=9,units="in",res=300,bg="white")
 grid.newpage()
 grid.rect(gp=gpar(fill="#F2F6F7",col=NA))
 txt <- function(t,x,y,size,col="#123044") grid.text(t,x,y,gp=gpar(fontsize=size,col=col,fontface="bold"))
 txt(c("RNA    /    let-7 microRNA alignment","DNA and protein    /    boundary cases")[k],.5,.955,19)
 for (i in 1:2) {
  x <- .25+(i-1)*.5
  txt(c("Before review fixes","After review fixes")[i],x,.894,14,c("#99502E","#00685E")[i])
  for(j in 1:2) {
   n <- (k-1)*2+j
   y <- .66-(j-1)*.415
   a <- data[[i]][[n]]
   metric <- if (n==4) paste(a$cells,"of 24 tiles") else paste("panel widths",paste(a$widths,collapse=" / "))
   txt(paste(c("Seed stars","GC summary","DNA seed","Protein stops")[n],metric,sep="   |   "),x,y+.172,11)
   pushViewport(viewport(x,y-.015,width=.475,height=.33))
   grid.rect(gp=gpar(col=NA,fill="white"))
   grid.draw(a$g)
   popViewport()
  }
 }
 dev.off()
}
