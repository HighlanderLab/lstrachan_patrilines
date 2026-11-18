#######################################################################################################################
#*****  Imputation and phasing accuracy against the simulated truth  *****
#######################################################################################################################
# Truth: pullSnpHaplo(PopMerged), rows <id>_1 (maternal) and <id>_2 (paternal), alleles 0/1.
# Phased (step 4): rows <id>_1 / <id>_2, alleles 0/1 (A = 0, C = 1, same coding as the truth).
#   Haplotype order is arbitrary here, so only orientation-free metrics (switch errors) are meaningful.
# Flipped (step 5): rows <id>_maternal / <id>_paternal. Here the order is the claim, so we also score
#   parent-of-origin accuracy.
#
# All phase metrics are computed ONLY at sites where the true genotype is heterozygous AND the phased
# genotype equals the true genotype. Homozygous sites carry no phase information, and including them
# (as check_haplotype() does) inflates concordance: one switch in the middle of a chromosome
# still gives ~75% "concordance" instead of ~50% at het sites.
#
# Per individual x chromosome:
#   n_snp        markers scored
#   geno_err     phased genotype != true genotype (excluded from the phase metrics)
#   n_het        informative sites (true het, genotype correct)
#   n_switch     orientation changes between consecutive informative sites
#   n_pointflip  single informative sites out of line with both neighbours (each costs 2 switches)
#   n_longswitch switches left after removing point flips (real changes of phase along the chromosome)
#   ser          n_switch / (n_het - 1)
#   orient_h1    share of informative sites where haplotype 1 (or "maternal") carries the true maternal allele
#   phase_major  max(orient_h1, 1 - orient_h1): orientation-free phase concordance
#   conc_all     old metric: share of ALL sites where haplotype 1 == true maternal haplotype
#######################################################################################################################

# Order markers by chromosome and position using a PLINK .map (chr, name, cM, bp)
marker_order <- function(map) {
  map <- map[order(map$V1, map$V4), ]
  data.frame(chr = map$V1, snp = map$V2, stringsAsFactors = FALSE)
}

# Phase statistics for one individual on one chromosome
# t1, t2: true maternal / paternal alleles; p1, p2: phased haplotype 1 / 2 (same marker order)
phase_stats_chr <- function(t1, t2, p1, p2) {
  ok <- !(is.na(t1) | is.na(t2) | is.na(p1) | is.na(p2))
  t1 <- t1[ok]; t2 <- t2[ok]; p1 <- p1[ok]; p2 <- p2[ok]
  tg <- t1 + t2
  pg <- p1 + p2
  geno_ok <- tg == pg
  inf <- geno_ok & tg == 1
  o <- p1[inf] == t1[inf]          # TRUE: hap1 carries the true maternal allele
  n_het <- length(o)

  n_switch <- 0L; n_pf <- 0L; n_long <- 0L
  if (n_het >= 2) {
    n_switch <- sum(o[-1] != o[-n_het])
    if (n_het >= 3) {
      i <- 2:(n_het - 1)
      pf <- i[o[i] != o[i - 1] & o[i - 1] == o[i + 1]]
      n_pf <- length(pf)
      o2 <- if (n_pf > 0) o[-pf] else o
      n_long <- if (length(o2) >= 2) sum(o2[-1] != o2[-length(o2)]) else 0L
    } else {
      n_long <- n_switch
    }
  }
  orient <- if (n_het > 0) mean(o) else NA_real_

  data.frame(
    n_snp = length(tg),
    geno_err = sum(!geno_ok),
    n_het = n_het,
    n_switch = n_switch,
    n_pointflip = n_pf,
    n_longswitch = n_long,
    ser = if (n_het >= 2) n_switch / (n_het - 1) else NA_real_,
    orient_h1 = orient,
    phase_major = if (n_het > 0) max(orient, 1 - orient) else NA_real_,
    conc_all = mean(p1 == t1)
  )
}

# Score a whole phased / flipped matrix against the truth
# phased:    matrix, rows <id><suffix[1]> / <id><suffix[2]>, columns = marker names
# truth:     pullSnpHaplo() matrix, rows <id>_1 / <id>_2
# map:       PLINK map of the array
# suffix:    c("_1", "_2") for step 4 output, c("_maternal", "_paternal") for step 5 output
# roles:     named character vector id -> role (worker / queen / dpq)
# thresholds for the chromosome class (meaningful only for flipped data)
score_phasing <- function(phased, truth, map, suffix = c("_1", "_2"), roles = NULL,
                          correct_thr = 0.95, inverted_thr = 0.05) {
  mo <- marker_order(map)
  mo <- mo[mo$snp %in% colnames(phased) & mo$snp %in% colnames(truth), ]
  rn <- rownames(phased)
  ids <- unique(sub(paste0("(", suffix[1], "|", suffix[2], ")$"), "", rn))
  ids <- ids[paste0(ids, "_1") %in% rownames(truth)]
  if (nrow(mo) == 0) stop("No markers shared between the phased matrix, the truth and the map")
  if (length(ids) == 0) stop("No individuals shared between the phased matrix and the truth")

  out <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    id <- ids[k]
    T1 <- truth[paste0(id, "_1"), mo$snp]
    T2 <- truth[paste0(id, "_2"), mo$snp]
    P1 <- as.numeric(phased[paste0(id, suffix[1]), mo$snp])
    P2 <- as.numeric(phased[paste0(id, suffix[2]), mo$snp])
    res <- lapply(base::split(seq_len(nrow(mo)), mo$chr), function(idx) {
      phase_stats_chr(T1[idx], T2[idx], P1[idx], P2[idx])
    })
    res <- do.call(rbind, res)
    res$chr <- as.integer(names(base::split(seq_len(nrow(mo)), mo$chr)))
    res$id <- id
    out[[k]] <- res
  }
  out <- do.call(rbind, out)
  out$role <- if (is.null(roles)) NA_character_ else unname(roles[out$id])
  out$chr_class <- ifelse(is.na(out$orient_h1), NA,
                   ifelse(out$orient_h1 >= correct_thr, "correct",
                   ifelse(out$orient_h1 <= inverted_thr, "inverted", "switched")))
  rownames(out) <- NULL
  out[, c("id", "role", "chr", setdiff(names(out), c("id", "role", "chr")))]
}

# Read a PLINK .ped (alleles 1/2, 0 = missing) into an id x marker genotype matrix (0/1/2, NA)
read_ped_genotypes <- function(ped_file, map) {
  ped <- data.table::fread(ped_file, header = FALSE, colClasses = "character")
  ids <- ped[[2]]
  a <- as.matrix(ped[, -(1:6)])
  a[a == "0"] <- NA
  a <- matrix(as.integer(a) - 1L, nrow = nrow(a))     # 1 -> 0 (A), 2 -> 1 (C)
  g <- a[, seq(1, ncol(a), 2), drop = FALSE] + a[, seq(2, ncol(a), 2), drop = FALSE]
  dimnames(g) <- list(ids, map$V2)
  g
}

# Imputation / genotype accuracy for one condition, per individual
# input:  genotype matrix given to Beagle (NA = missing), from read_ped_genotypes()
# phased: step 4 haplotype matrix (rows <id>_1 / <id>_2)
# truth:  pullSnpHaplo() matrix
score_imputation <- function(input, phased, truth, roles = NULL) {
  ids <- intersect(rownames(input), sub("_[12]$", "", rownames(phased)))
  ids <- ids[paste0(ids, "_1") %in% rownames(truth)]
  snps <- intersect(colnames(input), colnames(phased))
  out <- lapply(ids, function(id) {
    gi <- input[id, snps]
    gp <- as.numeric(phased[paste0(id, "_1"), snps]) + as.numeric(phased[paste0(id, "_2"), snps])
    gt <- truth[paste0(id, "_1"), snps] + truth[paste0(id, "_2"), snps]
    obs <- !is.na(gi)
    data.frame(
      id = id,
      n_snp = length(snps),
      n_missing = sum(!obs),
      imputed_correct = sum(gp[!obs] == gt[!obs]),
      n_input_err = sum(gi[obs] != gt[obs]),               # genotyping errors in the input
      n_changed = sum(gp[obs] != gi[obs]),                 # observed calls Beagle changed
      n_corrected = sum(gi[obs] != gt[obs] & gp[obs] == gt[obs]),
      n_output_err = sum(gp != gt)                         # all errors after Beagle
    )
  })
  out <- do.call(rbind, out)
  out$role <- if (is.null(roles)) NA_character_ else unname(roles[out$id])
  out
}

# Imputed vs true genotypes at the input-missing sites, for pooled concordance and r2 per condition
imputed_pairs <- function(input, phased, truth) {
  ids <- intersect(rownames(input), sub("_[12]$", "", rownames(phased)))
  ids <- ids[paste0(ids, "_1") %in% rownames(truth)]
  snps <- intersect(colnames(input), colnames(phased))
  do.call(rbind, lapply(ids, function(id) {
    miss <- snps[is.na(input[id, snps])]
    if (length(miss) == 0) return(NULL)
    data.frame(id = id, snp = miss,
               imputed = as.numeric(phased[paste0(id, "_1"), miss]) + as.numeric(phased[paste0(id, "_2"), miss]),
               true = truth[paste0(id, "_1"), miss] + truth[paste0(id, "_2"), miss])
  }))
}

# Raw step-4 object (*_AllChrs: rows = VCF sample IDs, cells "A C" etc.) -> rows <id>_1 / <id>_2, alleles 0/1
raw_to_haplotypes <- function(raw) {
  ids <- sub("^(1|AMEL)_", "", rownames(raw))
  h1 <- matrix(substr(raw, 1, 1), nrow = nrow(raw))
  h2 <- matrix(substr(raw, 3, 3), nrow = nrow(raw))
  code <- function(x) { y <- rep(NA_integer_, length(x)); y[x == "A"] <- 0L; y[x == "C"] <- 1L; y }
  out <- matrix(NA_integer_, nrow = 2 * nrow(raw), ncol = ncol(raw),
                dimnames = list(as.vector(rbind(paste0(ids, "_1"), paste0(ids, "_2"))), colnames(raw)))
  out[seq(1, nrow(out), 2), ] <- code(h1)
  out[seq(2, nrow(out), 2), ] <- code(h2)
  out
}

vcf_sample_ids <- function(vcf) {
  con <- file(vcf, "r"); on.exit(close(con))
  repeat { l <- readLines(con, n = 1); if (startsWith(l, "#CHROM")) break }
  strsplit(l, "\t")[[1]][-(1:9)]
}

# How many individuals in a step-4 *_PhasedHaplotypes_* object carry another individual's genotypes
# (compared with the raw Beagle output with its own IDs)
compare_labels <- function(pipeline, raw_hap) {
  ids <- intersect(sub("_[12]$", "", rownames(pipeline)), sub("_[12]$", "", rownames(raw_hap)))
  snps <- colnames(pipeline)
  g <- function(m, id) as.numeric(m[paste0(id, "_1"), snps]) + as.numeric(m[paste0(id, "_2"), snps])
  wrong <- vapply(ids, function(id) any(g(pipeline, id) != g(raw_hap, id)), logical(1))
  data.frame(n_ind = length(ids), n_wrong_label = sum(wrong),
             wrong_ids = paste(head(ids[wrong], 10), collapse = ","))
}
