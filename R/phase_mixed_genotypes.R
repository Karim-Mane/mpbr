#' Phase mixed genotypes based on the major call
#'
#' @param genotype A numeric matrix with the sample genotypes
#' @param ad A character matrix with the allelic depths supporting each genotype
#' @param i A numeric that represents the SNP position where the mixed genotypes
#'    been processed belonged to
#'
#' @returns A data frame with the indices of the mixed genotypes on the specific
#'    SNP position and their corresponding phased alleles. The function returns
#'    `NULL` when there is no mixed alleles at the target SNP position.
#' @keywords internal
#'
major_call_phasing <- function(genotype, ad, i) {
  are_mixed <- genotype[i, ] == 2 
  if (sum(are_mixed, na.rm = TRUE)) {
    idx_mixed <- as.numeric(which(genotype[i, ] == 2))
    depth <- unname(unlist(ad[i, idx_mixed]))
    depth[depth == "."] <- NA_character_
    ext1 <- function(x) {
      if (is.na(x) | !grepl(",", x, fixed = TRUE)) {
        return(NA)
      }
      unlist(strsplit(x, ",", fixed = TRUE))[[1]]
    }
    ext2 <- function(x) {
      if (is.na(x) | !grepl(",", x, fixed = TRUE)) {
        return(NA)
      }
      unlist(strsplit(x, ",", fixed = TRUE))[[2]]
    }
    ref <- as.numeric(unlist(lapply(depth, ext1)))
    alt <- as.numeric(unlist(lapply(depth, ext2)))
    major_call <- (ref / alt >= 2) | (alt / ref >= 2)
    good_depth <- (ref + alt) >= 5
    n_ok <- major_call & good_depth
    res <- data.frame(
      snp = i,
      idx_mixed = idx_mixed,
      depth = depth,
      ref = ref,
      alt = alt,
      good_depth = good_depth,
      major_call = major_call
    )
    
    are_ok <- major_call & good_depth & !is.na(good_depth)
    if (sum(are_ok)) {
      res <- res[are_ok, ]
      phased_genotype <- apply(res[, 4:5], 1, which.max) - 1
      return(
        data.frame(idx = res[["idx_mixed"]], phased_genotype = phased_genotype)
      )
    }
  }
  return(NULL)
}


#' Phase mixed genotypes based on a binomial distribution
#'
#' @param genotype A numeric matrix with the sample genotypes
#' @param ad A character matrix with the allelic depths supporting each genotype
#' @param i A numeric that represents the SNP position where the mixed genotypes
#'    been processed belonged to
#' @param maf A numeric with the MAF at the corresponding SNP described in the
#'    above parameter
#'
#' @returns A data frame with the indices of the mixed genotypes on the specific
#'    SNP position and their corresponding phased alleles. The function returns
#'    `NULL` when there is no mixed alleles at the target SNP position.
#' @keywords internal
#'
bernoulli_phasing <- function(genotype, ad, i, maf) {
  are_mixed <- genotype[i, ] == 2
  if (sum(are_mixed, na.rm = TRUE)) {
    idx_mixed <- as.numeric(which(genotype[i, ] == 2))
    depth <- unname(unlist(ad[i, idx_mixed]))
    depth[depth == "."] <- NA_character_
    ext1 <- function(x) {
      if (is.na(x) | !grepl(",", x, fixed = TRUE)) {
        return(NA)
      }
      unlist(strsplit(x, ",", fixed = TRUE))[[1]]
    }
    ext2 <- function(x) {
      if (is.na(x) | !grepl(",", x, fixed = TRUE)) {
        return(NA)
      }
      unlist(strsplit(x, ",", fixed = TRUE))[[2]]
    }
    ref <- as.numeric(unlist(lapply(depth, ext1)))
    alt <- as.numeric(unlist(lapply(depth, ext2)))
    good_depth <- (ref + alt) >= 5
    res <- data.frame(
      snp = i,
      idx_mixed = idx_mixed,
      depth = depth,
      ref = ref,
      alt = alt,
      good_depth = good_depth
    )
    
    # for mixed genotypes that have missing allelic depth or
    # the sum of allelic depths for both alleles is < 5,
    # the Bernoulli parameter is the initial MAF
    res[["phased_genotype"]] <- NA
    are_missing <- is.na(good_depth) | !good_depth
    if (sum(are_missing)) {
      res[["phased_genotype"]][are_missing] <- rbinom(
        n = sum(are_missing), size = 1, prob = maf
      )
    }
    
    are_ok <- good_depth & !is.na(good_depth)
    if (sum(are_ok)) {
      # define a function to calculate the Bernoulli parameter from the allelic
      # depth of the 2 alleles
      ext3 <- function(x) {
        y <- as.numeric(x[which.min(x)])
        param <- round(y / (sum(x)), 1)
      }
      maf_from_ad <- as.numeric(apply(res[are_ok, 4:5], 1, ext3))
      res[["phased_genotype"]][are_ok] <- rbinom(
        n = sum(are_ok), size = 1, prob = maf_from_ad #[are_ok]
      )
    }
    
    return(data.frame(
      idx = res[["idx_mixed"]],
      phased_genotype = res[["phased_genotype"]]
    ))
  }
  return(NULL)
}

#' Phase mixed genotypes
#'
#' Performs mixed genotypes phasing based on the number of reads supporting the
#' reference and alternative alleles (allelic depth i.e. `FORMAT/AD` column of
#' the VCF file) at each heterozygous site.
#'
#' @details At each heterozygous call, phasing is performed in the following
#'    order:
#'    \enumerate{
#'      \item based on major call: when the sum of reads supporting both alleles
#'          is > 5 and the number of reads supporting one allele is twice the
#'          other, the mixed genotype is replaced with the allele that has the
#'          major call.
#'      \item based on a binomial distribution: for a heterozygous call where
#'          the sum of reads supporting both alleles is > 5, but none of the
#'          allele has is supported by a number of reads twice greater that the
#'          other, it's phased using a binomial distribution which parameter is
#'          the minor allele frequency calculated from the allelic depths.
#'          For a heterozygous call where the sum of reads supporting both
#'          alleles is < 5, it's phased using a binomial distribution which
#'          parameter is the initial minor allele frequency of the corresponding
#'          SNPs position.
#'          Mixed calls with missing allelic depth values are set to `NA`.
#'   }
#'   This binomial-based assignment might end up increasing the frequency of
#'   either the reference or alternative allele. To minimise on this effect, the
#'   phasing process is performed across multiple iterations (`100` by default),
#'   and the correlation coefficients between the minor allele frequency (MAF)
#'   before and after each phasing iteration is calculated. At the end, the
#'   genotype file generated from the iteration with the highest correlation is
#'   kept for the downstream analyses.
#'
#' @param snpdata The input <SNPdata> object
#' @param vcf_file A character with the path to the VCF file used to generate
#'    the input <SNPdata> object.
#' @param niterations A numeric with number of phasing iterations. Default is
#'    100.
#' @param binomial A logical used to determine whether to perform binomial-based
#'    phasing after major call phasing or not. Default is `TRUE`. Set this to
#'    `FALSE` to keep mixed genotypes that do not meet the major call criteria. 
#' @param nthreads A numeric with the number of threads to use.
#'
#' @returns The input <SNPdata> object augmented with an additional table named
#'    as "Phased" containing the phased genotypes.
#'
#' @examples
#'   snpdata <- phase(
#'     snpdata,
#'     vcf_file = system.file("extdata", "test_data.vcf.gz", package = "mpbr"),
#'     binomial = TRUE,
#'     niterations = 100,
#'     nthreads = 4
#'   )
#' @export
phase <- function(snpdata, vcf_file,
                  binomial = TRUE, niterations = 100, nthreads = 4) {
  checkmate::assert_class(snpdata, "SNPdata")
  checkmate::assert_file_exists(vcf_file, access = "r")
  checkmate::assert_logical(binomial, any.missing = FALSE, len = 1,
                            null.ok = FALSE)
  checkmate::assert_numeric(niterations, lower = 10, finite = TRUE,
                            any.missing = FALSE, null.ok = FALSE)
  checkmate::assert_numeric(nthreads, lower = 4, finite = TRUE,
                            any.missing = FALSE, null.ok = FALSE)
  
  # extract the allelic depths
  cli::cli_progress_step("Extracting allelic depths from VCF file...")
  ad <- mpbr::extract_genotype(
    vcf_data = data.table::fread(
      file = vcf_file,
      skip = "#CHROM",
      header = TRUE,
      sep = "\t",
      nThread = nthreads
    ),
    which = "AD",
    nthreads = nthreads
  )
  
  # perform phasing based on major call
  cli::cli_progress_step("Performing major call phasing...")
  genotype <- snpdata[["GT"]]
  cli::cli_progress_bar(total = nrow(genotype), clear = TRUE)
  for (j in seq_len(nrow(genotype))) {
    res <- major_call_phasing(genotype, ad, j)
    if (!is.null(res)) {
      genotype[j, res[["idx"]]] <- res[["phased_genotype"]]
    }
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  
  # exit when user has set binomial to FALSE
  if (!binomial) {
    return(genotype)
  }
  
  # phase remaining mixed genotypes based on a Bernoulli distribution
  cli::cli_progress_step(
    "Phasing remaining mixed genotypes based on Bernoulli distribution..."
  )
  # get the initial MAF
  initial_maf <- snpdata[["details"]][["MAF"]]
  # create a vector to store the r
  correlations <- numeric(length = niterations)
  # create a temp folder for temp files
  tmp_folder <- file.path(tempdir(), "phasing")
  dir.create(tmp_folder)
  cli::cli_progress_bar(total = niterations, clear = TRUE)
  for (i in seq_len(niterations)) {
    # print(i)
    tmp_genotype <- genotype
    for (j in seq_len(nrow(tmp_genotype))) {
      # print(j)
      res <- bernoulli_phasing(tmp_genotype, ad, j, maf = initial_maf[j])
      if (is.null(res)) {
        next
      }
      tmp_genotype[j, res[["idx"]]] <- res[["phased_genotype"]]
    }
    # create a temp snpdata object so we can calculate MAF after phasing
    tmp_snpdata <- snpdata
    tmp_snpdata[["Phased"]] <- tmp_genotype
    saveRDS(tmp_genotype, file.path(tmp_folder, paste0("sim", i, ".RDS")))
    tmp_snpdata <- mpbr::compute_maf(
      tmp_snpdata, include_het = FALSE, genotype = "Phased", name = "MAF_Phased"
    )
    # calculate correlation coefficient between MAF before and after phasing
    correlations[i] <- cor(
      tmp_snpdata[["details"]][["MAF_Phased"]],
      initial_maf
    )
    cli::cli_progress_update()
  }
  cli::cli_progress_done("Phasing was performed successfully")
  
  idx <- which(correlations == max(correlations,na.rm = TRUE))
  snpdata[["Phased"]] <- readRDS(
    file.path(tmp_folder, paste0("sim", idx[1], ".RDS"))
  )
  
  unlink(tmp_folder, recursive = TRUE)
  return(snpdata)
}
