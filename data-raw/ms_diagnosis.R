# ==============================================================================
# File: data-raw/ms_diagnosis.R
# Purpose: Build the dataset `ms_diagnosis`: the two tables of Landis and Koch
#   (1977, Table 1, p. 161), transcribed from the paper. Rows are the
#   diagnoses of the New Orleans neurologist and columns those of the Winnipeg
#   neurologist, in the four diagnostic classes of the paper's Section 2.
#   The transcription is checked against the totals the paper states in its
#   text: 149 and 69 patients, with 64 and 33 on the diagonal.
#
# Run from the package root:  Rscript data-raw/ms_diagnosis.R
# Writes data/ms_diagnosis.rda.

classes <- c("certain", "probable", "possible", "doubtful")
make <- function(v) {
  matrix(as.numeric(v), 4, 4, byrow = TRUE,
         dimnames = list(new_orleans_neurologist = classes, winnipeg_neurologist = classes))
}
ms_diagnosis <- list(
  winnipeg = make(c(38, 5, 0, 1,
                    33, 11, 3, 0,
                    10, 14, 5, 6,
                    3, 7, 3, 10)),
  new_orleans = make(c(5, 3, 0, 0,
                       3, 11, 4, 0,
                       2, 13, 3, 4,
                       1, 2, 4, 14))
)
stopifnot(sum(ms_diagnosis$winnipeg) == 149, sum(diag(ms_diagnosis$winnipeg)) == 64,
          sum(ms_diagnosis$new_orleans) == 69, sum(diag(ms_diagnosis$new_orleans)) == 33)
save(ms_diagnosis, file = file.path("data", "ms_diagnosis.rda"), version = 2, compress = "xz")
