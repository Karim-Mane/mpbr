#' Calculate identity by state (IBS) between all pairs of samples in the
#' population. IBS represents the number of SNP positions where two sample are
#' similar.
#'
#' @param snpdata The input <SNPdata> object
#' @param genotype A string with the name of the matrix to be used. Default is
#'    "GT". The other possible values are "Phased", "Imputed", "Phased_imputed".
#'
#' @returns <SNPdata> object augmented with an extra field named `IBS`. It's a
#'    dissimilarity matrix i.e. 1-IBS.
#'
#' @examples
#' \dontrun{
#'   snpdata <- calculate_ibs(snpdata, genotype = "GT")
#' }
#'
#' @export
calculate_ibs <- function(snpdata, genotype = "GT") {
  checkmate::assert_class(snpdata, "SNPdata", null.ok = FALSE)
  checkmate::assert_character(genotype, any.missing = FALSE, null.ok = FALSE,
                              len = 1L)
  
  # check if user provided correct genotype matrix name
  genotype <- match.arg(
    genotype,
    choices = c("GT", "Phased", "Imputed", "Phased_imputed")
  )
  
  # transpose the genotype matrix to have samples in rows, SNPs in column
  # and create the output matrix
  x <- t(snpdata[[genotype]])
  y <- matrix(NA, nrow = nrow(x), ncol = nrow(x))
  cli::cli_progress_bar("Computing 1-IBS", total = nrow(x), clear = TRUE)
  for (i in seq_len(nrow(x))) {
    denominator <- ncol(x) - sum(is.na(x[i, ]))
    for (j in seq_len(nrow(x))) {
      m <- x[i, ] - x[j, ]
      y[i, j] <- 1 - (sum(m == 0, na.rm = TRUE) / denominator)
    }
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  colnames(y) <- rownames(y) <- rownames(x)
  snpdata[["IBS"]] <- y
  
  return(snpdata)
}
