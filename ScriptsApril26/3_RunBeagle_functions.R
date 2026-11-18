# Function to convert allele codes
convert_alleles <- function(allele) {
  if (allele == "1") {
    return("A")
  } else if (allele == "2") {
    return("C")
  } else if (allele == "9"){
    return("0")
    
  } else {
    return(allele)
} }



convert_ped_genotypes <- function(ped_data, GE = NULL) {
  # Applying the conversion function to each allele in the genotype columns
  genotype_data <- ped_data[, 7:ncol(ped_data)]

  # Convert each allele using the sapply function
  corrected_genotype_data <- apply(genotype_data, 2, function(column) sapply(column, convert_alleles))

  
  # Replace the original genotype data with the converted data
  ped_data[, 7:ncol(ped_data)] <- corrected_genotype_data
  
  return(ped_data)
}


# Write a Beagle 4.0 ped= file (famID childID fatherID motherID) whose IDs match the VCF sample IDs.
# PLINK names VCF samples FID_IID and the FID differs between scenarios (NoGE "1", WithGE "AMEL"),
# so the prefix is read from the VCF instead of being hard-coded. Beagle 4.0 silently ignores
# pedigree IDs it cannot find, so we stop here instead.
# drop_missing = TRUE (real data, where some pedigree individuals were not genotyped or failed QC):
# drop rows whose individual is not in the VCF and set parents that are not in the VCF to 0.
# The pedigree file can be whitespace-separated (id father mother) or a .csv with a header (ID,FID,MID).
write_beagle_ped <- function(pedigree_file, vcf_file, out_file, drop_missing = FALSE) {
  ped <- if (grepl("\\.csv$", pedigree_file)) {
    read.csv(pedigree_file, colClasses = "character")[, 1:3]
  } else {
    read.table(pedigree_file, colClasses = "character")[, 1:3]
  }
  colnames(ped) <- c("id", "father", "mother")
  ped <- ped[ped$id != "0", ]                      # maternal pedigree files start with a "0 0 0" row

  vcf_ids <- vcf_header_ids(vcf_file)
  prefix <- unique(sub("_[^_]*$", "_", vcf_ids))   # "1_" or "AMEL_"
  if (length(prefix) != 1) stop("VCF sample IDs do not share one FID prefix: ", paste(head(prefix), collapse = ", "))

  add <- function(x) ifelse(x == "0", "0", paste0(prefix, x))
  out <- data.frame(add(ped$id), add(ped$id), add(ped$father), add(ped$mother))

  if (drop_missing) {
    keep <- out[[2]] %in% vcf_ids
    for (j in 3:4) out[[j]][!out[[j]] %in% vcf_ids] <- "0"
    message("write_beagle_ped: dropped ", sum(!keep), " individuals not in the VCF; ",
            sum(ped$father[keep] != "0" & out[[3]][keep] == "0") + sum(ped$mother[keep] != "0" & out[[4]][keep] == "0"),
            " parents not in the VCF set to 0")
    out <- out[keep, ]
  }

  missing <- setdiff(setdiff(unlist(out), "0"), vcf_ids)
  if (length(missing) > 0) stop(length(missing), " pedigree IDs not found in ", vcf_file, ": ", paste(head(missing), collapse = ", "))

  write.table(out, out_file, quote = FALSE, row.names = FALSE, col.names = FALSE)
  invisible(out)
}


# Sample IDs from the #CHROM line of a VCF (plain or gzipped)
vcf_header_ids <- function(vcf_file) {
  con <- gzfile(vcf_file, "r"); on.exit(close(con))
  repeat {
    l <- readLines(con, n = 1)
    if (length(l) == 0) stop("No #CHROM line in ", vcf_file)
    if (startsWith(l, "#CHROM")) break
  }
  strsplit(l, "\t")[[1]][-(1:9)]
}
