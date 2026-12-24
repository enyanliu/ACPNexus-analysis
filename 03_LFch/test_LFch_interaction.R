args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop('Usage: Rscript test_LFch_interaction.R <contrasts> <output>')
base <- normalizePath(args[1], winslash='/', mustWork=TRUE)
dir.create(args[2], recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(args[2], winslash='/', mustWork=TRUE)
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(DOSE))
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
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
index_sets <- function(sets) {
  indices <- lapply(sets, function(ids) {
    as.integer(na.omit(match(as.character(ids), rownames(x))))
  })
  indices[lengths(indices) >= 10 & lengths(indices) <= 500]
}
sets <- c(index_sets(ee[[1]]$gsea_kegg@geneSets), index_sets(ee[[1]]$gsea_go@geneSets))
focal <- c(Glutathione_metabolism = "hsa00480", Oxidative_phosphorylation = "hsa00190",
           Response_to_oxidative_stress = "GO:0006979")
stopifnot(length(sets) == 5902, !anyDuplicated(names(sets)),
          all(lengths(sets[focal]) == c(41, 123, 339)), all(table(group) == 3))

test_sets <- function(indices, samples, method) {
  ans <- lapply(colnames(cts), function(n) {
    mat <- x[, samples, drop = FALSE]
    des <- design[samples, , drop = FALSE]
    if (method == "fry") {
      z <- fry(mat, indices, des, contrast = cts[, n], sort = "none")
    } else {
      z <- camera(mat, indices, des, contrast = cts[, n], inter.gene.cor = 0.01, sort = FALSE)
    }
    data.frame(ID = rownames(z), comparison = n, NGenes = z$NGenes,
               Direction = z$Direction, PValue = z$PValue)
  })
  result <- do.call(rbind, ans)
  stopifnot(nrow(result) == length(indices) * ncol(cts), all(is.finite(result$PValue)))
  result$BH <- p.adjust(result$PValue, "BH")
  result
}

all_fry <- test_sets(sets, seq_len(ncol(x)), "fry")
all_camera <- test_sets(sets, seq_len(ncol(x)), "camera")
write.csv(all_fry, file.path(out, "interaction_fry_all.csv"), row.names = FALSE)
write.csv(all_camera, file.path(out, "interaction_camera_all.csv"), row.names = FALSE)
result <- subset(all_fry, ID %in% focal)
names(result)[names(result) == "BH"] <- "fry_BH_17706"
competitive <- subset(all_camera, ID %in% focal)
names(competitive)[3:6] <- c("camera_NGenes", "camera_Direction", "camera_PValue", "camera_BH_17706")
result <- merge(result, competitive, by = c("ID", "comparison"))
stopifnot(nrow(result) == 9, all(result$NGenes == result$camera_NGenes))
result$program <- names(focal)[match(result$ID, focal)]

scores <- sapply(sets[focal], function(idx) colMeans(x[idx, , drop = FALSE]))
write.csv(data.frame(si, scores, check.names = FALSE), file.path(out, "interaction_scores.csv"), row.names = FALSE)
effects <- do.call(rbind, lapply(focal, function(id) {
  model <- lm.fit(design, scores[, id])
  change <- as.numeric(crossprod(cts, model$coefficients))
  variance <- diag(t(cts) %*% solve(crossprod(design)) %*% cts)
  se <- sqrt(variance * sum(model$residuals^2) / model$df.residual)
  half <- qt(0.975, model$df.residual) * se
  data.frame(ID = id, comparison = colnames(cts), delta = change,
             lower = change - half, upper = change + half, row.names = NULL)
}))
result <- merge(result, effects, by = c("ID", "comparison"))
write.csv(result, file.path(out, "LFch_interaction_gene_sets.csv"), row.names = FALSE)
for(n in colnames(cts)){
 tt<-topTable(fit2,coef=n,number=Inf,sort.by='none')
 tt$ENTREZID<-rownames(tt)
 tt$SYMBOL<-map$SYMBOL[match(tt$ENTREZID,as.character(map$ENTREZID))]
 write.csv(tt,file.path(out,paste0('interaction_',n,'.csv')),row.names=FALSE)
}
write.csv(si,file.path(out,'interaction_sample_design.csv'),row.names=FALSE)
write.csv(data.frame(program = rep(names(focal), lengths(sets[focal])),
                     ENTREZID = rownames(x)[unlist(sets[focal])]),
          file.path(out, "interaction_gene_sets.csv"), row.names = FALSE)
loo <- do.call(rbind, lapply(seq_len(ncol(x)), function(i) {
  refit <- test_sets(sets[focal], seq_len(ncol(x))[-i], "fry")
  names(refit)[names(refit) == "BH"] <- "BH_across_9_directional_tests"
  refit$program <- names(focal)[match(refit$ID, focal)]
  refit$omitted_sample <- colnames(x)[i]
  refit
}))
write.csv(loo, file.path(out, "interaction_leave_one_out.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "interaction_R_session.txt"))
print(result[, c("program", "comparison", "delta", "fry_BH_17706", "camera_BH_17706")])
