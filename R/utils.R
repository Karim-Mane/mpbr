
#' Extract the sample ids from a VCF file
#'
#' @param vcf_file The path to the input VCF file
#'
#' @returns A vector with the sample ids
#' @keywords internal
#'
get_sample_ids <- function(vcf_file) {
  header_line <- data.table::fread(
    cmd = sprintf('zgrep "^#CHROM" %s', vcf_file),
    header = FALSE,
    sep = "\t",
    nThread = 4,
    tmpdir = getwd()
  )
  
  sample_ids <- unlist(header_line[1, ], use.names = FALSE)[-(1:9)]
  return(sample_ids)
}

#' remove the "exon_" prefix from character string
#'
#' @param x the input character string
#'
#' @return the input character string without the prefix "exon_"
#' @keywords internal
#' @noRd
#'
rm_prf1 <- function(x) {
  checkmate::assert_character(x, any.missing = FALSE, null.ok = FALSE)
  as.character(gsub("exon_", "", x, fixed = TRUE))
}

#' remove the "utr_" preffix from a character
#'
#' @param x the input character string
#'
#' @return the input character string without the preffix "utr_"
#' @keywords internal
#' @noRd
#'
rm_prf2 <- function(x) {
  checkmate::assert_character(x, any.missing = FALSE, null.ok = FALSE)
  as.character(gsub("utr_", "", x, fixed = TRUE))
}

#' split a character on '.'
#'
#' @param x the input character string
#'
#' @return a `vector` of `character` obtained after splitting the input
#'    character based on '.'
#' @keywords internal
#' @noRd
#'
rm_suf <- function(x) {
  checkmate::assert_character(x, any.missing = FALSE, null.ok = FALSE)
  as.character(unlist(strsplit(x, ".", fixed = TRUE))[[1L]])
}

#' Delete a set of SNPs from a VCF file
#'
#' @param vcf the input VCF file
#' @param loci_to_be_retained the name of the file that contains the set of loci
#'    to be retained.
#' @param path the path to the directory that contains the input files. This is
#'    also where the output files will be stored.
#' @param index the index of the input VCF file
#'
#' @return the path to the filtered VCF file
#' @keywords internal
#'
remove_snps_from_vcf <- function(vcf, loci_to_be_retained, path, index = 1L) {
  checkmate::assert_file_exists(vcf)
  checkmate::assert_character(loci_to_be_retained, any.missing = FALSE,
                              null.ok = FALSE)
  checkmate::assert_directory_exists(path)
  checkmate::assert_numeric(index, lower = 0L, len = 1L, null.ok = FALSE,
                            any.missing = FALSE)
  target_loci  <- file.path(path, loci_to_be_retained)
  header       <- file.path(path, "Header.txt")
  body         <- file.path(path, "Body.txt")
  correct_rows <- file.path(path, "Good_snps.txt")
  filtered_vcf <- file.path(path, paste0("Filtered_snps_", index, ".vcf"))
  system(sprintf("bcftools view -h %s > %s", vcf, header))
  system(sprintf("bcftools view -H %s > %s", vcf, body))
  system(sprintf("awk -F'\t' 'NR==FNR{c[$1$2]++;next};c[$1$2] > 0' %s %s > %s",
                 target_loci, body, correct_rows))
  system(sprintf("cat %s %s > %s", header, correct_rows, filtered_vcf))
  system(sprintf("bgzip %s", filtered_vcf))
  system(sprintf("rm -f %s %s %s", header, body, correct_rows))
  filtered_vcf <- file.path(path, paste0("Filtered_snps_", index, ".vcf.gz"))
  
  as.character(filtered_vcf)
}

#' Check whether the specified genotype matrix is part of the `snpdata` object
#'
#' @inheritParams phase 
#'
#' @returns Invisibly returns TRUE if the specified genotype matrix is part of
#'    the `snpdata` object, raises an error otherwise.
#' @keywords internal
#'
check_genotype_matrix <- function(snpdata, genotype) {
  if (!(genotype %in% names(snpdata))) {
    elts <- names(snpdata)
    gt_matrices <- elts[!(elts %in% c("meta", "details", "vcf"))] # nolint: object_usage_linter
    cli::cli_abort(
      c("x" = "The specified genotype matrix {.strong genotype} does not exist.",
        "i" = "Current genotype matrices are: {.code {gt_matrices}}")
    )
  }
  invisible(TRUE)
}


#' Find intersect between multiple character vectors
#'
#' @param ... Two more character vectors provided independently or as elements
#'    of a list 
#'
#' @returns A character vector with the intersect between the specified elements
#' @export
#'
#' @examples
#' resistant_genes <- c("MDR1", "CRT", "K13", "DHFR")
#' geneset1 <- c("MDR1", "CRT", "DHPS")
#' geneset2 <- c("CRT", "K13", "MDR1")
#' find_multi_intersect(resistant_genes, geneset1, geneset2)
find_multi_intersect <- function(...) {
  Reduce(intersect, list(...))
}


#' Classify SNPs based on its functional annotation provided by annotation
#' programs such as snpEff.
#'
#' @param x A character with the functional annotation for the given SNP
#'
#' @returns A character with the class assigned to the specific SNP. Possible
#'    values are: `unannotated`, `missense_variant`, `other_coding`,
#'    `synonymous_variant`, `splice`, `intron_variant`, `UTR`, `regulatory`,
#'    `noncoding_transcript`
#' @export
#'
#' @examples
#' snp_class <- classify_snp(
#'   x = "upstream_gene_variant,downstream_gene_variant"
#' )
classify_snp <- function(x) {
  
  if (is.na(x) || x == "") return("unannotated")
  
  effects <- unlist(strsplit(x, "[,&]"))
  effects <- trimws(effects)
  
  if ("missense_variant" %in% effects) {
    return("missense")
  }
  
  if (any(effects %in% c(
    "stop_gained", "stop_lost",
    "start_lost", "frameshift_variant",
    "inframe_insertion", "inframe_deletion"
  ))) {
    return("other_coding")
  }
  
  if ("synonymous_variant" %in% effects) {
    return("synonymous")
  }
  
  if (any(grepl("splice", effects))) {
    return("splice")
  }
  
  if ("intron_variant" %in% effects) {
    return("intronic")
  }
  
  if (any(effects %in% c(
    "5_prime_UTR_variant",
    "3_prime_UTR_variant"
  ))) {
    return("UTR")
  }
  
  if (any(effects %in% c(
    "upstream_gene_variant",
    "downstream_gene_variant"
  ))) {
    return("regulatory")
  }
  
  if ("non_coding_transcript_exon_variant" %in% effects) {
    return("noncoding_transcript")
  }
  
  if ("intergenic_region" %in% effects) {
    return("intergenic")
  }
  
  if ("stop_retained_variant" %in% effects) {
    return("stop_retained")
  }
  
  return("other")
}