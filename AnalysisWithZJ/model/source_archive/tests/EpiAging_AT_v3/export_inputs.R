args <- commandArgs(trailingOnly=TRUE)
root <- args[1]; task <- args[2]
.libPaths(c('/storage/zhangyanxiaoLab/suzhuojie/R/x86_64-pc-linux-gnu-library/4.2/',.libPaths()))
suppressPackageStartupMessages(library(data.table))
setDTthreads(4)
common <- file.path(root,'00_common')
depth <- fread(file.path(common,'celltype_depth_rank.tsv'))
top <- depth[selected_top50==TRUE]
normcell <- function(x) gsub('[[:space:]-]+','_',gsub('/','',trimws(x),fixed=TRUE))
id <- function(t,c) paste(tolower(t),normcell(c),sep='_')
write_table <- function(d,p) {
  dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
  if(file.exists(p)) stop('Refusing to overwrite ',p)
  tmp <- paste0(p,'.tmp')
  fwrite(d,tmp,sep='\t',quote=FALSE,na='NA',compress=if(grepl('gz$',p)) 'gzip' else 'none',nThread=4,compressLevel=1)
  stopifnot(file.rename(tmp,p))
}
started <- format(Sys.time(),'%Y-%m-%dT%H:%M:%S%z')
if(task=='rna') {
  src <- '/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/2.rnaLevel/differentialGeneAnalysis/RNA.edgeR.list.rds'
  rna <- readRDS(src); metadata <- list(); smeta <- list()
  for(t in names(rna)) for(c in names(rna[[t]])) {
    key <- id(t,c); d <- as.data.frame(rna[[t]][[c]])
    stopifnot(!anyDuplicated(rownames(d)),all(c('fdr','logFC') %in% names(d)))
    sample_cols <- grep('-(Old|Young)-mouse[^-]+-.+$',names(d),value=TRUE)
    if(length(sample_cols)==0) stop('No RNA sample columns: ',key)
    ages <- sub('^.*-(Old|Young)-mouse[^-]+-.+$','\\1',sample_cols)
    smeta[[key]] <- data.table(celltype_id=key,tissue_source=t,celltype_source=c,sample=sample_cols,age=ages)
    metadata[[key]] <- data.table(celltype_id=key,tissue_source=t,celltype_source=c,RNA_present=TRUE,
      RNA_n_genes=nrow(d),RNA_n_Young=sum(ages=='Young'),RNA_n_Old=sum(ages=='Old'))
    if(!key %in% top$celltype_id) next
    label <- ifelse(!is.na(d$fdr)&!is.na(d$logFC)&d$fdr<0.05&d$logFC>0.3,'up',
      ifelse(!is.na(d$fdr)&!is.na(d$logFC)&d$fdr<0.05&d$logFC< -0.3,'down','unchanged'))
    labels <- data.table(gene_id=rownames(d),logFC=d$logFC,fdr=d$fdr,type=label,
      label=match(label,c('unchanged','up','down'))-1L,
      source_type=if('type' %in% names(d)) as.character(d$type) else NA_character_,
      missing_rna_stat=is.na(d$fdr)|is.na(d$logFC))
    write_table(labels,file.path(common,'export/rna_raw',paste0('RNA_LABEL__',key,'.tsv.gz')))
    expr <- data.table(gene_id=rownames(d),d[,sample_cols,drop=FALSE])
    write_table(expr,file.path(common,'export/rna_raw',paste0('RNA__',key,'.tsv.gz')))
    cat('RNA',key,nrow(d),'genes\n')
  }
  meta <- rbindlist(metadata);stopifnot(!anyDuplicated(meta$celltype_id),setequal(meta$celltype_id,depth$celltype_id))
  write_table(meta,file.path(common,'rna_registry.tsv'))
  write_table(rbindlist(smeta),file.path(common,'rna_sample_manifest.tsv'))
} else {
  marks <- c('H3K27ac','H3K4me3','H3K4me1','H3K36me3','H3K27me3','H3K9me3')
  stopifnot(task %in% marks)
  res <- if(task %in% marks[1:3]) 'bin1kb' else 'bin10kb'
  src <- file.path('/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/3.histoneLevel',task,res,'differentialBinAnalysis/counts.rds')
  cat('Reading',task,src,'\n');flush.console()
  mat <- readRDS(src)
  stopifnot(is.matrix(mat),is.numeric(mat),!anyDuplicated(rownames(mat)),!anyDuplicated(colnames(mat)))
  expected <- if(res=='bin1kb') 2730901L else 273121L
  stopifnot(nrow(mat)==expected)
  pat <- '^([^:]+):(.+)_(Old|Young)_(mouse[^_]+)_(.+)$'
  good <- grepl(pat,colnames(mat))
  if(!all(good)) {write_table(data.table(sample=colnames(mat)[!good]),file.path(common,paste0(task,'_unparsed.tsv')));stop('Unparsed samples')}
  parts <- regmatches(colnames(mat),regexec(pat,colnames(mat)))
  meta <- rbindlist(lapply(parts,function(x)data.table(sample=x[1],tissue_source=x[2],celltype_source=x[3],age=x[4],mouse_id=x[5],assay_id=x[6])))
  meta[,celltype_id:=id(tissue_source,celltype_source)]
  meta[,mark:=task];meta[,counts_column:=seq_len(.N)]
  stopifnot(length(unique(meta$tissue_source))==13L,any(meta$tissue_source=='skin'))
  stopifnot(all(unique(meta$celltype_id) %in% depth$celltype_id))
  rng <- range(mat);stopifnot(all(is.finite(rng)),rng[1]>=0)
  lib <- colSums(mat)
  stopifnot(all(is.finite(lib)),all(lib>0))
  meta[,library_size:=lib];meta[,model_age:=ifelse(age=='Young','m3','m27')]
  write_table(meta,file.path(common,paste0('samples_',task,'.tsv')))
  write_table(data.table(feature_id=rownames(mat)),file.path(common,'bin_coordinates',paste0(task,'.tsv.gz')))
  coords <- sub('^[^:]+:','',rownames(mat));st <- as.integer(sub('-.*$','',coords));en<-as.integer(sub('^.*-','',coords))
  stopifnot(all(is.finite(st)),all(is.finite(en)),all(st>=1),all(en>=st))
  width<-en-st+1L;bin_size<-if(res=='bin1kb') 1000L else 10000L
  stopifnot(all(width<=bin_size),all((st-1L)%%bin_size==0L))
  audit <- data.table(mark=task,rows=nrow(mat),columns=ncol(mat),skin_columns=sum(meta$tissue_source=='skin'),
    tissues=length(unique(meta$tissue_source)),parsed_columns=sum(good),zero_library_columns=sum(lib==0),
    min_bin_width=min(width),max_bin_width=max(width),started_at=started)
  write_table(audit,file.path(common,paste0('counts_qc_',task,'.tsv')))
  for(key in top$celltype_id) {
    selected <- meta[celltype_id==key]
    # Missing one or both ages is recorded; no age is fabricated.
    if(!all(c('Young','Old') %in% selected$age)) {cat('MISSING',task,key,'\n');next}
    average <- function(age_name) {
      ix<-selected[age==age_name,counts_column]
      ans<-numeric(nrow(mat))
      for(j in ix) ans<-ans + mat[,j]/lib[j]*1e6/length(ix)
      ans
    }
    out<-data.table(feature_id=rownames(mat),m3=average('Young'),m27=average('Old'))
    stopifnot(all(is.finite(out$m3)),all(is.finite(out$m27)),abs(sum(out$m3)-1e6)<1e-5,abs(sum(out$m27)-1e6)<1e-5)
    write_table(out,file.path(common,'export/histone_raw',paste0(task,'__',key,'.tsv.gz')))
    cat(task,key,'exported\n');flush.console()
  }
}
cat('DONE',task,format(Sys.time()),'\n')
