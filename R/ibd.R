#' @title Construct the genotype file for IBD inference between sample pairs.
#'
#' @description 
#' this function filter out SNPs and isolates that do not satisfy the given MAF and missingness cut-offs 
#' @inheritParams compute_maf snpdata genotype
#' @param exclude A character with the path to the file that contains the
#'    genomic regions to be removed from the output object. An example of such
#'    genomic regions could be regions under selective sweep which are conserved
#'    across all isolates of the same population. The file must contain the 03
#'    columns named as `chrom`, `start`, and `end`.
#' @param output_dir A character with path to folder where the generated file
#'    will be stored.
#' @param group_col_name A character with the name of the column, in the sample
#'    metadata table, that contains the group that each sample belongs to.
#'
#' @returns A character with the path to the created genotype file.
#'
#' @examples
#' \dontrun{
#'   # create the SNPdata object
#'   snpdata <- get_snpdata(
#'     vcf_file = system.file("extdata", "test_data.vcf.gz", package = "mpbr"),
#'     meta_file = system.file("extdata", "sample_metadata.RDS",
#'                             package = "mpbr"),
#'     output_dir = getwd(),
#'     gaf = file.path("data", "PlasmoDB-68_Pfalciparum3D7_Curated_GO.gaf.gz"),
#'     gff = file.path("data", "PlasmoDB-68_Pfalciparum3D7.gff")
#'  )
#'   # create IBD input files assuming that samples are grouped by their country
#'   # of origin
#'   dir <- create_ibd_genotype_file(
#'     snpdata <- snpdata,
#'     genotype = "GT",
#'     exclude = NULL,
#'     output_dir = NULL,
#'     group_col_name = "country"
#'   )
#' }
#' @export
create_ibd_genotype_file <- function(snpdata, genotype = "GT",
                                     exclude = NULL, output_dir = NULL,
                                     group_col_name) {
  checkmate::assert_data_frame(exclude, min.rows = 1, ncols = 1,
                               null.ok = TRUE)
  checkmate::check_names(exclude, identical.to = c("chrom", "start", "end"))
  checkmate::assert_character(output_dir, len = 1, null.ok = TRUE)
  checkmate::assert_character(group_col_name, len = 1, null.ok = FALSE,
                              any.missing = FALSE)
  genotype <- match.arg(genotype, choices = c("GT", "Phased"))
  
  # remove regions specified in exclude
  if (file.exists(exclude)) {
    excluded_regions <- data.table::fread(exclude)
    snpdata <- mpbr::remove_region_from_snpdata(
      snpdata = snpdata,
      chrom = excluded_regions[["chrom"]],
      start = excluded_regions[["start"]],
      end = excluded_regions[["end"]]
    )
  }
  
  # create the output directory if it does not already exist
  if (is.null(output_dir)) {
    output_dir <- file.path(tempdir(), "ibd_input_files")
  }
  dir.create(output_dir)
  
  # extract relevant data from the snpdata object
  meta <- snpdata[["meta"]]
  genotype <- snpdata[[genotype]]
  details <- snpdata[["details"]]
  genotype <- data.frame(t(genotype))
  rownames(genotype) <- NULL
  
  # extract populations from the meta table
  pops <- unique(meta[[group_col_name]])
  
  # construct IBD input files per population
  for (pop in pops) {
    target <- meta[meta[[group_col_name]] == pop, ][["sample"]]
    idx <- match(target, names(genotype))
    L <- list(
      X = subset(genotype, select = idx),
      chroms = details[["Chrom"]],
      pos = details[["Pos"]],
      samps = target
    )
    saveRDS(L, file.path(output_dir, paste0(pop,'_ibd_enotype.RDS')))
  }
  
  cli::cli_alert_info(
    "Output files are stored in {.file {output_dir}}."
  )
  return(output_dir)
}
