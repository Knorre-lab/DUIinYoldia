# Standalone R alternatives to the project ggtree sessions.
# Use the support labels already present in the three supplied trees.
library(ape)
dir.create("build",showWarnings=FALSE)
for (gene in c("cox1","syn","nonsyn")) {
  x <- read.tree(file.path("data/trees",paste0(gene,".nwk")))
  stopifnot("Lottia_goshimai" %in% x$tip.label)
  x <- root(x,outgroup="Lottia_goshimai",resolve.root=TRUE,edgelabel=TRUE)
  col <- ifelse(grepl("_M$",x$tip.label),"darkblue",
                ifelse(grepl("_F($|_)",x$tip.label),"firebrick","black"))
  pdf(file.path("build",paste0(gene,"_R.pdf")),width=12,height=ifelse(gene=="cox1",14,7))
  plot(x,tip.color=col,cex=.8,label.offset=.01)
  bs <- suppressWarnings(as.numeric(x$node.label))
  ok <- which(is.finite(bs))
  if(length(ok)>0) nodelabels(text=round(100*bs[ok]),node=Ntip(x)+ok,frame="none",adj=c(.5,-.4),cex=.54)
  axisPhylo()
  dev.off()
}
