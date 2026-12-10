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

# ---- Genetic map for Beagle (map=) ---------------------------------------------------------------
# Beagle 4.0 has no recombination-rate option: without map= it assumes 1 cM = 1 Mb. This writes a
# PLINK-format map (chr, id, cM, bp) for exactly the markers in vcf_file, so chromosome names and
# positions match what Beagle reads. Give ONE of:
#   rate_cM_per_Mb: named vector of chromosome-wide rates (names = VCF chromosome names); cM = bp/1e6 * rate
#   plink_map:      a PLINK .map whose column 3 already holds cM (sim: AlphaSimR's own genetic map);
#                   markers are matched by ID.
# Beagle needs cM non-decreasing along each chromosome; this is checked.
write_beagle_map <- function(vcf_file, out_file, rate_cM_per_Mb = NULL, plink_map = NULL) {
  if (is.null(rate_cM_per_Mb) == is.null(plink_map)) stop("write_beagle_map: give exactly one of rate_cM_per_Mb or plink_map")
  sites <- read.table(text = system(paste0("bcftools query -f '%CHROM\\t%ID\\t%POS\\n' ", vcf_file), intern = TRUE),
                      colClasses = c("character", "character", "numeric"), col.names = c("chr", "id", "bp"))
  if (!is.null(rate_cM_per_Mb)) {
    miss <- setdiff(unique(sites$chr), names(rate_cM_per_Mb))
    if (length(miss) > 0) stop("write_beagle_map: no rate for chromosome(s) ", paste(miss, collapse = ", "))
    sites$cM <- sites$bp / 1e6 * rate_cM_per_Mb[sites$chr]
  } else {
    pm <- read.table(plink_map, colClasses = c("character", "character", "numeric", "numeric"))
    sites$cM <- pm$V3[match(sites$id, pm$V2)]
    if (anyNA(sites$cM)) stop("write_beagle_map: ", sum(is.na(sites$cM)), " VCF markers not found in ", plink_map)
  }
  sites <- sites[order(sites$chr, sites$bp), ]
  bad <- unlist(tapply(sites$cM, sites$chr, function(x) any(diff(x) < 0)))
  if (any(bad)) stop("write_beagle_map: cM decreases along chromosome(s) ", paste(names(bad)[bad], collapse = ", "))
  write.table(sites[, c("chr", "id", "cM", "bp")], out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  message("write_beagle_map: ", nrow(sites), " markers, map length ", round(sum(tapply(sites$cM, sites$chr, function(x) diff(range(x))))), " cM -> ", out_file)
  invisible(sites)
}

# Chromosome-wide recombination rates (cM/Mb) for the real data, Table 2 of the user's source
# (16 chromosomes, total 3735.3 cM over 162.1 Mb, average 23.2 cM/Mb; likely Beye et al. 2006,
# Genome Research - confirm). The SNP positions are on Amel_4.5, the published rates on the older
# assembly's physical lengths, so applied to Amel_4.5 positions the maps come out somewhat longer than
# the published cM (e.g. chr 1 ~713 vs 613 cM).
honeybee_rates_cM_per_Mb <- c("1" = 23.9, "2" = 24.6, "3" = 24.1, "4" = 27.6, "5" = 21.4, "6" = 21.2,
                              "7" = 23.4, "8" = 20.9, "9" = 24.6, "10" = 24.8, "11" = 20.3, "12" = 21.2,
                              "13" = 23.4, "14" = 24.6, "15" = 22.1, "16" = 22.8)
