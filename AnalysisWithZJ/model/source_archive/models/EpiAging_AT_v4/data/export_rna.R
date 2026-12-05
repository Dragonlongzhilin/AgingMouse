args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
src <- '/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/2.rnaLevel/differentialGeneAnalysis/RNA.edgeR.list.rds'
x <- readRDS(src)
d <- as.data.frame(x[[args[1]]][[args[2]]])
stopifnot(all(c('fdr','PValue','logFC') %in% names(d)),!anyDuplicated(rownames(d)))
out <- data.frame(gene_id=rownames(d), fdr=sprintf('%.17g',d$fdr),PValue=sprintf('%.17g',d$PValue),logFC=sprintf('%.17g',d$logFC))
write.table(out,args[3],sep='\t',quote=FALSE,row.names=FALSE)
