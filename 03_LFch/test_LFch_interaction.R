args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop('Usage: Rscript test_LFch_interaction.R <contrasts> <output>')
base <- normalizePath(args[1], winslash='/', mustWork=TRUE)
dir.create(args[2], recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(args[2], winslash='/', mustWork=TRUE)
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(DOSE))
models <- c('MM1R','MM1S','RPMI8226')
ee <- lapply(models,function(m){e<-new.env();p<-file.path(base,paste0('LFch_',m,'_vs_control'),'R_results_nobatch',paste0('GSE273287__LFch_',m,'_vs_control_analysis_no_batch.RData'));load(p,envir=e);e})
names(ee)<-models
common <- Reduce(intersect,lapply(ee,function(e)rownames(e$logCPM_analysis)))
x <- do.call(cbind,lapply(ee,function(e)e$logCPM_analysis[common,,drop=FALSE]))
si <- do.call(rbind,lapply(ee,function(e)e$sample_info))
stopifnot(identical(colnames(x),as.character(si$sample_id)),ncol(x)==18)
maps <- do.call(rbind,lapply(ee,function(e)e$res_unique[,c('matrix_id','SYMBOL','ENTREZID')]))
maps <- unique(maps)
map <- maps[match(common,maps$matrix_id),]
keep <- !is.na(map$ENTREZID)&nzchar(as.character(map$ENTREZID))
x <- x[keep,,drop=FALSE];map<-map[keep,]
x <- avereps(x,ID=as.character(map$ENTREZID))
group <- factor(paste(si$model,si$group,sep='_'))
design <- model.matrix(~0+group);colnames(design)<-levels(group)
fit <- lmFit(x,design)
cts <- makeContrasts(
 RPMI8226_minus_MM1R=(RPMI8226_EXP-RPMI8226_CK)-(MM1R_EXP-MM1R_CK),
 RPMI8226_minus_MM1S=(RPMI8226_EXP-RPMI8226_CK)-(MM1S_EXP-MM1S_CK),
 MM1S_minus_MM1R=(MM1S_EXP-MM1S_CK)-(MM1R_EXP-MM1R_CK),levels=design)
fit2 <- eBayes(contrasts.fit(fit,cts),trend=TRUE)
sets <- list(Glutathione_metabolism=ee[[1]]$gsea_kegg@geneSets[['hsa00480']],
 Oxidative_phosphorylation=ee[[1]]$gsea_kegg@geneSets[['hsa00190']],
 Response_to_oxidative_stress=ee[[1]]$gsea_go@geneSets[['GO:0006979']])
indices <- lapply(sets,function(z)which(rownames(x)%in%as.character(z)))
stopifnot(all(lengths(indices)>=10))
result <- do.call(rbind,lapply(colnames(cts),function(n){
 z<-fry(x,index=indices,design=design,contrast=cts[,n],sort='none')
 z$program<-rownames(z);z$comparison<-n;z
}))
result$BH_across_9_directional_tests<-p.adjust(result$PValue,'BH')
result$BH_across_9_mixed_tests<-p.adjust(result$PValue.Mixed,'BH')
write.csv(result,file.path(out,'LFch_interaction_gene_sets.csv'),row.names=FALSE)
for(n in colnames(cts)){
 tt<-topTable(fit2,coef=n,number=Inf,sort.by='none')
 tt$ENTREZID<-rownames(tt)
 tt$SYMBOL<-map$SYMBOL[match(tt$ENTREZID,as.character(map$ENTREZID))]
 write.csv(tt,file.path(out,paste0('interaction_',n,'.csv')),row.names=FALSE)
}
write.csv(si,file.path(out,'interaction_sample_design.csv'),row.names=FALSE)
write.csv(data.frame(program=rep(names(sets),lengths(sets)),ENTREZID=unlist(sets)),file.path(out,'interaction_gene_sets.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'interaction_R_session.txt'))
saveRDS(list(design=design,contrasts=cts,genes=rownames(x),feature_rule='unique Entrez; average mapped features',source='archived normalized expression, not raw counts',n=table(group)),file.path(out,'interaction_design.rds'))
print(result[,c('program','comparison','NGenes','Direction','PValue','BH_across_9_directional_tests')])
loo <- do.call(rbind,lapply(seq_len(ncol(x)),function(i){
 xx<-x[,-i,drop=FALSE];dd<-design[-i,,drop=FALSE]
 z<-do.call(rbind,lapply(colnames(cts),function(n){
  tt<-fry(xx,index=indices,design=dd,contrast=cts[,n],sort='none')
  tt$program<-rownames(tt);tt$comparison<-n;tt
 }))
 z$BH_across_9_directional_tests<-p.adjust(z$PValue,'BH')
 z$omitted_sample<-colnames(x)[i];z
}))
write.csv(loo,file.path(out,'interaction_leave_one_out.csv'),row.names=FALSE)
print(aggregate(BH_across_9_directional_tests~program+comparison,loo,max))
