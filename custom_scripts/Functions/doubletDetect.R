########## ---- scRNA-seq ---- ##########

####Using DoubletFinder function for Doublet detection
# The input Seurat object, the request has been filtered, PCA, FindClusters, etc.

#' @param annotation seurat result
#' @param GT GT is a vector containing "Singlet" and "Doublet" calls recorded using sample multiplexing classification and/or in silico geneotyping results 
#' @param doublet.rate the doublet rate, doubletDetect.doubletRate.txt or automatically calculated based on 10X

#' @author Zhilin Long

FunctionDoubletFinder <- function(Seurat.object, PCs, doublet.rate = "10X", annotation = NULL, pN_value = 0.25, GT = FALSE, sct = FALSE, seed = 12345, num.cores = 10){
    set.seed(seed)
    require(DoubletFinder) #Require cleanup of low-quality cells in advance; v2.0.4
    patient <- paramSweep(Seurat.object, PCs = PCs, sct = sct, num.cores = num.cores)
    gt.calls <- summarizeSweep(patient, GT = GT)
    
    if(!is.numeric(doublet.rate)){
        if(doublet.rate == "10X"){
            dbr <- 0.008 * (nrow(Seurat.object@meta.data) / 1000) # 10X genomics
        }else{
            doubletRate <- read.table(doublet.rate, header = T, sep = "\t", stringsAsFactors = F)
            cell.ranges <- round(nrow(Seurat.object@meta.data)/1000, 0)*1000
            dbr <- doubletRate[which(doubletRate[, 2] == cell.ranges), 3]/100
        }
    }else{
        dbr <- doublet.rate
    }
    cat("    doublet.rate: ", dbr, "\n")

    #Computes and visualizes the mean-variance normalized bimodality coefficient (BCmvn) score for each pK value tested during doubletFinder_ParamSweep. 
    #Optimal pK for any scRNA-seq data can be manually discerned as maxima in BCmvn distributions. 
    #If ground-truth doublet classifications are available, BCmvn is plotted along with mean ROC AUC for each pK.
    sweep <- find.pK(gt.calls)
    pK_value <- as.numeric(as.character(sweep$pK[sweep$BCmetric == max(sweep$BCmetric)])) # optimal pK

    par(mar=c(5,4,4,8)+1,cex.main=1.2,font.main=2)
    plot(x = as.numeric(as.character(sweep$pK)), y = sweep$BCmetric, pch = 16,type="b", col = "blue",lty=1)
    abline(v=pK_value,lwd=2,col='red',lty=2)
    title("The BCmvn distributions")
    text(pK_value,max(sweep$BCmetric),as.character(pK_value),pos = 4,col = "red")

    #potential doublet rate，
    nExp_poi <- round(dbr*nrow(Seurat.object@meta.data))
    if(is.null(annotation)){
        Seurat.object <- doubletFinder(Seurat.object, PCs = PCs, pN = pN_value, pK = pK_value, nExp = nExp_poi, reuse.pANN = NULL, sct = sct)
        label <- paste0("DF.classifications_", pN_value, "_", pK_value,'_', nExp_poi)
    }else{
        annotations <- Seurat.object@meta.data[, annotation]
        homotypic.prop <- modelHomotypic(annotations)
        nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
        pANN_value <- paste0("pANN_", pN_value, "_", pK_value, '_', nExp_poi)

        # https://github.com/chris-mcginnis-ucsf/DoubletFinder/issues/225#issuecomment-2786505997
        Seurat.object <- doubletFinder(Seurat.object, PCs = PCs, pN = pN_value, pK = pK_value, nExp = nExp_poi, reuse.pANN = NULL, sct = sct)
        Seurat.object <- doubletFinder(Seurat.object, PCs = PCs, pN = pN_value, pK = pK_value, nExp = nExp_poi.adj, reuse.pANN = pANN_value, sct = sct)
        label <- paste0("DF.classifications_", pN_value, "_", pK_value,'_', nExp_poi.adj)
    }
    Seurat.object@meta.data$DoubletFinder.prediction <- Seurat.object@meta.data[, label]
    
    # remove label information
    idx <- grep("pANN|DF.classifications", colnames(Seurat.object@meta.data))
    Seurat.object@meta.data <- Seurat.object@meta.data[,-idx]

    return(Seurat.object)
}
