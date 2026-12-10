# Run from the repository root with Rscript --vanilla example.R.
# The first synthetic cell is missing counts from an omitted gene. The second
# also differs on retained genes. Reverse the TSV row order to exercise pairing.
suppressPackageStartupMessages(library(Matrix))
work <- tempfile("rna-example-")
dir.create(work)
run_example <- function() {
  on.exit(unlink(work, recursive=TRUE))
  m <- as(Matrix(c(3,1,2,4,2,0), nrow=3, sparse=TRUE), "dgCMatrix")
  dimnames(m) <- list(c("a","b","c"), c("cell1","cell2"))
  saveRDS(m, file.path(work, "counts.rds"))
  writeLines(c("barcode\tdonor\tnCount_RNA\tx_total",
               "cell2\tD1\t6\t5","cell1\tD1\t6\t4"), file.path(work,"cells.tsv"))
  for (nested in c(TRUE,FALSE)) {
    writeLines(if (nested) c("a","b") else c("a","extra"), file.path(work,"genes.txt"))
    dest <- file.path(work,paste0("output-",nested,".csv"))
    paths <- c("reconcile.R",file.path(work,c("counts.rds","cells.tsv","genes.txt")),dest)
    stopifnot(system2("Rscript", c("--vanilla", shQuote(paths))) == 0L)
    r <- subset(read.csv(dest), donor == "ALL")
    if (nested) {
      stopifnot(r$discordant_matrix_exact == 1, r$discordant_matrix_nonexact == 1)
    } else {
      stopifnot(is.na(r$discordant_matrix_exact), r$distinct_H_only_names == 1)
    }
  }
  cat("Both synthetic checks passed.\n")
}
run_example()
