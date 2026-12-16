#' Find the power of 10 that turns the proportion into a number between 1 and 10
#'
#' @param x A numeric value to be converted
#' @param digits A numeric with the number of number of digits to be considered
#'
#' @returns A data frame with the conversion details
#' @keywords internal
per_n <- function(x, digits = 1) {
  exponent <- floor(log10(x))
  n <- 10^(-exponent) # the "per N" denominator
  value <- round(x * n, digits)
  data.frame(
    x = x,
    value = value,
    per = n,
    label = sprintf(
      "This also means that on average about %s in a %s sites differed when 2 genomes were compared.",
      value,
      format(n, big.mark = ",", scientific = FALSE)
    )
  )
}

#' Compute pairwise genome-wide nucleotide diversity
#'
#' @param snpdata The input <SNPdata> object
#' @param genotype A character with the name of the genotype matrix to be used
#' @param genome_size A numeric with the genome size
#'
#' @returns A matrix with the pairwise nucleotide diversity
#' @export
#'
#' @examples
#' \dontrun{
#'   pie <- compute_pie(
#'     snpdata = snpdata,
#'     genotype = "GT"
#'     genome_size = 23292622
#'   )
#' }
compute_pie <- function(snpdata, genotype = "GT", genome_size = 23292622) {
  x <- t(snpdata[[genotype]])
  y <- matrix(NA, nrow = nrow(x), ncol = nrow(x))
  cli::cli_progress_bar("Computing nucleotide diversity", total = nrow(x),
                        clear = TRUE)
  for (i in seq_len(nrow(x))) {
    for (j in seq_len(nrow(x))) {
      m <- x[i, ] - x[j, ]
      y[i, j] <- ncol(x) - sum(m == 0, na.rm = TRUE) - sum(is.na(x[i, ]))
    }
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  y[upper.tri(y)] <- NA
  colnames(y) <- rownames(x)
  rownames(y) <- rownames(x)
  
  overall_pie <- round(mean(y, na.rm = TRUE) / genome_size, 6)
  msg <- per_n(overall_pie)
  cli::cli_h2("Genome-wide Nucleotype Diversity")
  cli::cli_inform("The overall nucleotide diversity is {.val {overall_pie}}.")
  cli::cli_alert(
    "{.emph This also means that on average about {.val {msg[[\"value\"]]}} \\\
    in a {.val {msg[[\"per\"]]}} sites differed when 2 genomes were compared.}"
  )
  
  return(y)
}
