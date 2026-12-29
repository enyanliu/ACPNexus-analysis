# Source-defined positive hits and StAMP51.2 transcriptional responses
library(data.table)
library(edgeR)
library(limma)
setDTthreads(2)
dir.create("results",showWarnings=FALSE)
read_input=function(key)fread(paste0("data/",key,".tsv"))
save_result=function(d,key)fwrite(d,paste0("results/",key,".tsv"),sep="\t",na="NA")
screen=read_input("screen")
g=read_input("guides")
t=g[,.(guide_median=median(LFC),n_guides=.N,n_positive=sum(LFC>0),worst=if(.N>1)min(sapply(1:.N,function(i)median(LFC[-i])))else NA_real_),by=Gene]
for(z in c(5,10,15,20,25,30)){
 a=g[Control>=z,.(eff=if(.N>=2)median(LFC)else NA_real_),by=Gene];setnames(a,'eff',paste0('min',z));t=merge(t,a,by='Gene',all.x=T)
}
screen=merge(screen,t,by="Gene")
screen[,median_rank:=rank(-guide_median,ties.method="min")]
rna=read_input("expression")
counts=read_input("counts")
cnt=as.matrix(counts[,-1]);rownames(cnt)=counts$Gene
stopifnot(ncol(cnt)==9,!anyDuplicated(screen$Gene),!anyDuplicated(rna$Gene))
# Published thresholds from the GSE307218 study, doi:10.1038/s41420-025-02817-x, Fig. 5
hits=screen[MAGeCK_LFC>1 & RRA_FDR<0.10]
m=merge(rna,screen,by="Gene")
stopifnot(nrow(screen)==18032,nrow(rna)==12715,nrow(m)==11006,nrow(hits)==10)
norm=function(x){
 y=DGEList(x)
 calcNormFactors(y[rowSums(cpm(y)>1)>=3,,keep.lib.sizes=FALSE])
}
fit=function(idx,group){
 y=norm(cnt[,idx])
 design=model.matrix(~rep(0:1,each=3))
 f=eBayes(lmFit(voom(y,design,plot=FALSE),design),robust=TRUE)
 u=topTable(f,coef=2,number=Inf,sort.by="none",confint=.95)
 a=data.table(Gene=rownames(u),fc=u$logFC,q=u$adj.P.Val,lo=u$CI.L,hi=u$CI.R)
 setnames(a,2:5,paste0(group,c("_fc","_q","_lo","_hi")))
 a
}
m=merge(m,fit(1:6,"R1"),by="Gene",all.x=TRUE)
m=merge(m,fit(c(1:3,7:9),"R2"),by="Gene",all.x=TRUE)
m[,down_both:=R1_fc < -1 & R2_fc < -1 & R1_q < .05 & R2_q < .05]
m[,published_hit:=Gene%in%hits$Gene]
h=merge(hits,m[,.(Gene,R1_fc,R1_q,R2_fc,R2_q,down_both,matched=TRUE)],by="Gene",all.x=TRUE)
h[is.na(matched),matched:=FALSE]
setorder(h,-matched,R1_fc,na.last=TRUE)
h[,batch2_reads:=rowSums(cnt)[Gene]]
save_result(h,"hits")
save_result(m,"shared")
save_result(m[Gene%in%c("B4GALT5","ST3GAL5","UGCG")],"knockdown_genes")
save_result(data.table(sample=colnames(cnt),group=rep(c("Vehicle","R1","R2"),each=3),logCPM=cpm(norm(cnt),log=TRUE,prior.count=1)["B4GALT5",]),"sample_values")
guides=copy(g)
save_result(guides[Gene%in%h[down_both==TRUE,Gene]][order(Gene,sgrna)],"candidate_guides")
# Genome-wide checks are independent of the source-defined comparison.
joint=function(label,x,y,rule="max"){
 i=which(is.finite(x)&is.finite(y));a=rank(x[i]);b=rank(-y[i])
 v=switch(rule,max=pmax(a,b),mean=(a+b)/2,geometric=sqrt(a*b))
 data.table(method=label,eligible=length(i),Gene=m$Gene[i],RNA_rank=a,guide_rank=b,joint_rank=rank(v,ties.method="min"))
}
r=m$log2FoldChange
tt=rbindlist(c(list(joint("primary",r,m$guide_median),joint("mean",r,m$guide_median,"mean"),
 joint("geometric",r,m$guide_median,"geometric"),joint("R1",m$R1_fc,m$guide_median),joint("R2",m$R2_fc,m$guide_median),
 joint("omission",r,m$worst),joint("both",pmax(m$R1_fc,m$R2_fc),m$min10),
 joint("signed",sign(r)*(-log10(pmax(m$padj,1e-300))),m$guide_median)),
 lapply(c(5,10,15,20,25,30),function(k)joint(paste0("min",k),r,m[[paste0("min",k)]]))))
save_result(tt[method=="primary"][order(joint_rank)],"joint_ranks")
save_result(tt[Gene%in%h[down_both==TRUE,Gene]],"sensitivity")
z=m[R1_fc<0 & R2_fc<0 & R1_q<.05 & R2_q<.05 & n_guides==4 & n_positive==4]
save_result(z[order(-guide_median)],"concordant")
stopifnot(sum(h$matched)==8,sum(h$down_both,na.rm=TRUE)==2,nrow(z)==212)
print(h[,.(Gene,MAGeCK_LFC,RRA_FDR,matched,R1_fc,R2_fc,down_both)])
print(m[Gene%in%c("B4GALT5","UGCG","ST3GAL5"),.(Gene,R1_fc,R1_lo,R1_hi,R2_fc,R2_lo,R2_hi)])


# Recompute the fixed hit set with alternative screen FDR limits for comparison.
fd=c(.05,.10,.15,.20)
checks=rbindlist(lapply(fd,function(cut){
 z=m[MAGeCK_LFC>1 & RRA_FDR<cut & down_both==TRUE]
 data.table(screen_FDR=cut,n=nrow(z),genes=paste(sort(z$Gene),collapse=", "))
}))
save_result(checks,"alternative_FDR")
print(checks)
