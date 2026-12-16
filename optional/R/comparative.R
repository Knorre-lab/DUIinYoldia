# Standalone port of the relevant plot sections of Pictures_to_art.R and test_script.R.
# Run from the repository root with ggplot2 >= 3.4.
library(ggplot2)
dir.create("build",showWarnings=FALSE)
saveplot <- function(p,n) ggsave(file.path("build",paste0(n,"_R.pdf")),p,width=9,height=5)
read_set <- function(x) read.csv(file.path("data/comparative",paste0(x,".csv")))
scores <- data.frame(similarity=c(scan("data/maps/shuffled.txt",quiet=TRUE),
                                  scan("data/maps/generated.txt",quiet=TRUE)),
                     distribution=rep(c("Shuffled","Random"),each=999))
saveplot(ggplot(scores,aes(similarity,fill=distribution))+
         geom_histogram(binwidth=.5,center=42,position="dodge",alpha=.6)+
         scale_fill_manual(values=c(Shuffled="#66c2a2",Random="#7382a5"))+
         geom_vline(xintercept=49.64,linetype=3,colour="firebrick")+
         labs(x="Similarity (%)",y="Frequency")+theme_bw(),"Fig3B")
x <- read_set("trimmed_counts")
x$Female <- log10(pmax(1,x$library_female*150/x$Gene_length/0.9006))
x$Male <- log10(pmax(1,x$library_male*150/x$Gene_length))
long <- rbind(transform(x,gonad="Female",value=Female),transform(x,gonad="Male",value=Male))
saveplot(ggplot(long,aes(Gene_name,value,fill=Gender))+geom_col(position="dodge")+
         scale_fill_manual(values=c(female="#52b69d",male="#ed924b"),labels=c("F","M"))+
         facet_grid(gonad~.)+theme_bw()+labs(x=NULL,y="log10(read depth)",fill="Mitotype")+
         theme(axis.text.x=element_text(angle=60,hjust=1)),"Fig4B")
x$within <- ifelse(x$Gender=="female",x$Female,x$Male)
x$cross <- ifelse(x$Gender=="female",x$Male,x$Female)
saveplot(ggplot(x,aes(within,cross))+geom_point()+geom_smooth(method="lm",formula=y~x)+
         geom_text(aes(label=Gene_name),nudge_y=.08,size=2.5)+facet_wrap(~Gender)+theme_bw()+
         labs(x="Same-sex gonad, log10(depth)",y="Opposite-sex gonad, log10(depth)"),"FigS4")
w <- read_set("concatenated_omega")
pairs <- subset(w,Species %in% intersect(Species[Sex=="female"],Species[Sex=="male"]))
saveplot(ggplot(w,aes(Sex,w))+geom_violin(aes(fill=Sex),alpha=.55)+
         geom_line(data=pairs,aes(group=Species),alpha=.25)+geom_point(size=.6)+
         scale_fill_manual(values=c("#bc626a","#716d99","#854e94"))+theme_bw()+
         labs(y="Omega (dN/dS)",x=NULL)+guides(fill="none"),"Fig7")
for (mode in c("nt","aa")) {
  tab <- read_set(paste0("divergence_",mode))
  tab$Species <- gsub("_"," ",tab$Species)
  saveplot(ggplot(tab,aes(Divergence,reorder(Species,Divergence,mean),colour=Gene))+
           geom_point(size=2)+theme_bw()+labs(y=NULL),if(mode=="nt") "FigS5" else "FigS6")
  if(mode=="nt") points <- merge(w,subset(tab,Gene=="cox1",select=c(Species,Divergence)),by="Species")
}
saveplot(ggplot(points,aes(Divergence,w,colour=Taxa))+geom_point(size=2)+facet_wrap(~Sex)+
         labs(x="COX1 nucleotide divergence",y="Concatenated omega")+theme_bw(),"FigS7")
