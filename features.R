args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(Matrix))
counts <- readRDS(args[1])
stopifnot(inherits(counts, "sparseMatrix"))
meta <- read.csv(args[2], stringsAsFactors=FALSE)
features <- readLines(args[3])
positions <- match(features, rownames(counts))
found <- which(!is.na(positions))
idx <- match(colnames(counts), meta$barcode)
lib <- as.numeric(Matrix::colSums(counts))
stopifnot(all(lib > 0), !anyNA(idx), !anyDuplicated(idx), length(idx) == nrow(meta),
          all(lib == meta$nCount_RNA[idx]))
selected <- counts[positions[found],,drop=FALSE]
normalized <- selected %*% Diagonal(x=10000/lib)
normalized@x <- log1p(normalized@x)
groups <- meta$donor[idx]
means <- do.call(rbind,lapply(sort(unique(groups)),function(d) {
    mask <- groups == d
    data.frame(donor=d,cells=sum(mask),feature=features[found],
               mean_log1p_CP10k=as.numeric(Matrix::rowMeans(normalized[,mask,drop=FALSE])))
}))
write.csv(means,args[4],row.names=FALSE)
sample <- unlist(lapply(split(seq_along(groups),groups),function(k) {
    k[unique(round(seq(1,length(k),length.out=min(10,length(k)))))]
}),use.names=FALSE)
batch <- data.frame(count=as.vector(as.matrix(selected[,sample])),denominator=rep(lib[sample],each=length(found)),
                    R_feature=as.vector(as.matrix(normalized[,sample])))
write.csv(batch,args[5],row.names=FALSE)
