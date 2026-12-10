#######################################################################################################################
#*****  3b: Imputation accuracy by K-fold (default 10-fold) masking cross-validation: functions  *****
#######################################################################################################################
# Idea
#   In the real data the genotype calls given to Beagle are the only "truth" we have, and Beagle's AR2/DR2
#   are model-based and close to 1 by construction (see Notes/2026-11-17_Imputation_Phasing_Accuracy.md).
#   So we measure imputation accuracy empirically:
#     1. Every OBSERVED call (individual x marker) is put into one of K folds, separately per individual,
#        so every individual loses ~1/K of its calls in every fold.
#     2. For fold k the calls in fold k are set to missing and Beagle is re-run exactly as in step 3
#        (same options, same pedigree, one run per chromosome).
#     3. The imputed genotypes at the masked cells are compared with the hidden calls.
#   After K folds every observed call has been masked and imputed exactly once, so the result is a full
#   "CV-imputed" genotype matrix of the same shape as the input.
#
#   The masks depend only on the input VCF and the seed, NOT on the pedigree, so matPed / recPed / noPed
#   are compared on exactly the same masked cells (paired comparison).
#   Masking 1/K of the calls makes the data sparser than in the real run (0.5% missing in WithGE),
#   so the CV accuracy is a slightly conservative estimate.
#
# Coding
#   Dosages are ALT-allele counts in the VCF's own REF/ALT coding (0/1/2, NA = missing).
#   In the simulation the truth (pullSnpHaplo: A = 0, C = 1) is converted to the same coding with REF.
#
# Metrics (per fold, then mean / SD over folds; or pooled over all folds)
#   conc        share of masked calls imputed to the same genotype
#   conc_het    the same, only masked heterozygous calls
#   conc_hom_minor / conc_hom_major   the same, for homozygous minor / major calls
#   r2_gt       squared correlation between imputed genotype and hidden call
#   r2_ds       squared correlation between imputed dosage (Beagle DS) and hidden call
#   per marker: empirical dosage r2 across all masked cells, next to Beagle's own DR2 (calibration check)
#   simulation only: concordance with the TRUE genotype, and for cells whose observed call was a genotyping
#                    error, how often the imputed genotype equals the truth (would the error be corrected?)
#######################################################################################################################
suppressMessages(library(data.table))

maf_breaks <- c(0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5)

#---- VCF input / output ---------------------------------------------------------------------------------------------

# Read a VCF (plain or gzipped). Returns the ## header lines, the 9 fixed columns and the sample fields
# as a character matrix (markers x samples). Rows are keyed CHROM:POS:ID.
read_vcf <- function(vcf, gt_only = FALSE) {
  con <- gzfile(vcf, "r")
  header <- character(0)
  repeat {
    l <- readLines(con, n = 1)
    if (length(l) == 0) { close(con); stop("No #CHROM line in ", vcf) }
    if (startsWith(l, "#CHROM")) break
    header <- c(header, l)
  }
  close(con)
  cmd <- if (grepl("\\.gz$", vcf)) paste("zcat", shQuote(vcf)) else paste("cat", shQuote(vcf))
  body <- fread(cmd = paste(cmd, "| grep -v '^#'"), sep = "\t", header = FALSE, colClasses = "character")
  cols <- strsplit(l, "\t")[[1]]
  setnames(body, c("CHROM", cols[-1]))
  fixed <- as.data.frame(body[, 1:9])
  smp <- as.matrix(body[, -(1:9)])
  rm(body)
  if (gt_only && any(fixed$FORMAT != "GT")) {          # keep only GT so masked cells are just "./."
    smp[] <- sub(":.*$", "", smp)
    fixed$FORMAT <- "GT"
  }
  key <- paste(fixed$CHROM, fixed$POS, fixed$ID, sep = ":")
  if (anyDuplicated(key)) stop("Duplicated markers (CHROM:POS:ID) in ", vcf)
  rownames(smp) <- key
  list(header = header, fixed = fixed, smp = smp, key = key)
}

# GT strings ("0/1", "0|1", "1|0:0.98:...", "./.") -> ALT dosage (0/1/2, NA). Biallelic, diploid.
gt_dosage <- function(x) {
  a1 <- suppressWarnings(as.integer(substr(x, 1, 1)))
  a2 <- suppressWarnings(as.integer(substr(x, 3, 3)))
  d <- a1 + a2
  if (is.matrix(x)) d <- matrix(d, nrow = nrow(x), dimnames = dimnames(x))
  d
}

# Beagle 4.0 sample field "GT:DS:GP" -> DS (ALT dose)
field_ds <- function(x) suppressWarnings(as.numeric(sub("^[^:]*:([^:]*).*$", "\\1", x)))

# Write a VCF in which the cells with mask == TRUE are set to missing
write_masked_vcf <- function(v, mask, out) {
  g <- v$smp
  g[mask] <- "./."
  writeLines(c(v$header, paste(c("#CHROM", names(v$fixed)[-1], colnames(g)), collapse = "\t")), out)
  dt <- cbind(as.data.table(v$fixed), as.data.table(g))
  fwrite(dt, out, sep = "\t", quote = FALSE, col.names = FALSE, append = TRUE)
  invisible(out)
}

#---- Folds ----------------------------------------------------------------------------------------------------------

# Assign every observed cell to one of K folds, balanced within each individual (column).
# Returns an integer matrix: 0 = missing in the input (never masked), 1..K = fold.
make_folds <- function(obs, K = 10, seed = 1) {
  fold <- matrix(0L, nrow(obs), ncol(obs), dimnames = dimnames(obs))
  set.seed(seed)
  for (j in seq_len(ncol(obs))) {
    i <- which(obs[, j])
    fold[i, j] <- sample(rep_len(seq_len(K), length(i)))
  }
  fold
}

#---- Beagle ---------------------------------------------------------------------------------------------------------

# One Beagle 4.0 run (same options as in 3_RunBeagle_*.R). ped = NULL runs without a pedigree.
run_beagle <- function(beagleJar, vcf, out, chrom, ped = NULL, map = NULL, nthreads = 1, javaMem = "-Xmx8g") {
  cmd <- paste("java", javaMem, "-jar", beagleJar,
               paste0("gt=", vcf),
               if (!is.null(map)) paste0("map=", map),
               if (!is.null(ped)) paste0("ped=", ped),
               paste0("out=", out),
               "phase-its=20 impute-its=20 burnin-its=20",
               paste0("chrom=", chrom),
               paste0("nthreads=", nthreads))
  status <- system(cmd, ignore.stdout = TRUE)
  if (status != 0 || !file.exists(paste0(out, ".vcf.gz"))) stop("Beagle failed (status ", status, "): ", cmd)
  invisible(paste0(out, ".vcf.gz"))
}

# Full K-fold masking CV for one input VCF and one pedigree.
#   input_vcf  the VCF given to Beagle in step 3
#   ped        Beagle ped= file whose IDs match the VCF (write_beagle_ped()), or NULL for no pedigree
#   map        Beagle map= file for the input VCF's markers (write_beagle_map()), as in step 3
#   tmpDir     working directory for the masked VCFs and Beagle output of this condition.
#              Each finished fold is saved as fold<k>.rds there, so a killed job resumes where it stopped.
#   logDir     Beagle .log files are copied here (to check, e.g., that the pedigree was read)
#   seed       seed for the fold assignment (use the same seed for all pedigrees of one input VCF)
# Returns a list with the input dosages, the CV-imputed genotypes / dosages (each observed cell imputed
# once, when its fold was masked), the fold matrix and Beagle's DR2 per marker x fold.
impute_cv <- function(input_vcf, ped = NULL, map = NULL, K = 10, seed = 1, tmpDir, logDir = tmpDir,
                      beagleJar, nthreads = 1, javaMem = "-Xmx8g", keepTmp = FALSE) {
  dir.create(tmpDir, recursive = TRUE, showWarnings = FALSE)
  dir.create(logDir, recursive = TRUE, showWarnings = FALSE)
  v <- read_vcf(input_vcf, gt_only = TRUE)
  obs <- gt_dosage(v$smp)
  fold <- make_folds(!is.na(obs), K = K, seed = seed)
  chroms <- unique(v$fixed$CHROM)

  imp <- matrix(NA_integer_, nrow(obs), ncol(obs), dimnames = dimnames(obs))
  ds <- matrix(NA_real_, nrow(obs), ncol(obs), dimnames = dimnames(obs))
  dr2 <- matrix(NA_real_, nrow(obs), K, dimnames = list(rownames(obs), paste0("fold", seq_len(K))))
  run_time <- rep(NA_real_, K)

  for (k in seq_len(K)) {
    foldFile <- file.path(tmpDir, paste0("fold", k, ".rds"))
    if (file.exists(foldFile)) {
      message("Fold ", k, ": already done, reading ", foldFile)
      res <- readRDS(foldFile)
    } else {
      t0 <- Sys.time()
      mask <- fold == k
      message("Fold ", k, ": masking ", sum(mask), " calls (", round(100 * mean(mask[!is.na(obs)]), 2), "% of observed)")
      maskedVcf <- file.path(tmpDir, paste0("fold", k, "_masked.vcf"))
      write_masked_vcf(v, mask, maskedVcf)

      outs <- list()
      for (chr in chroms) {
        out <- file.path(tmpDir, paste0("fold", k, "_chr", chr))
        run_beagle(beagleJar, maskedVcf, out, chrom = chr, ped = ped, map = map, nthreads = nthreads, javaMem = javaMem)
        file.copy(paste0(out, ".log"), file.path(logDir, paste0("fold", k, "_chr", chr, ".beagle.log")), overwrite = TRUE)
        outs[[chr]] <- read_vcf(paste0(out, ".vcf.gz"))
      }
      # Stack the chromosomes and put markers / samples in the input order
      o_smp <- do.call(rbind, lapply(outs, `[[`, "smp"))
      o_info <- unlist(lapply(outs, function(x) x$fixed$INFO))
      rm(outs)
      ri <- match(v$key, rownames(o_smp))
      ci <- match(colnames(obs), colnames(o_smp))
      if (anyNA(ci)) stop("Samples missing from the Beagle output")
      if (anyNA(ri)) warning(sum(is.na(ri)), " markers missing from the Beagle output in fold ", k)
      o_smp <- o_smp[ri, ci, drop = FALSE]

      idx <- which(mask)
      cells <- o_smp[idx]
      res <- list(idx = idx,
                  imp = gt_dosage(cells),
                  ds = field_ds(cells),
                  dr2 = suppressWarnings(as.numeric(sub("^.*DR2=([^;]*).*$", "\\1", o_info[ri]))),
                  run_time = as.numeric(difftime(Sys.time(), t0, units = "mins")))
      saveRDS(res, foldFile)
      if (!keepTmp) unlink(c(maskedVcf, list.files(tmpDir, pattern = paste0("^fold", k, "_chr.*\\.vcf\\.gz"), full.names = TRUE)))
      message("Fold ", k, ": done in ", round(res$run_time, 1), " min")
    }
    imp[res$idx] <- res$imp
    ds[res$idx] <- res$ds
    dr2[, k] <- res$dr2
    run_time[k] <- res$run_time
  }

  list(markers = v$fixed[, c("CHROM", "POS", "ID", "REF", "ALT")], key = v$key,
       samples = colnames(obs), obs = obs, imp = imp, ds = ds, fold = fold, dr2 = dr2,
       K = K, seed = seed, ped = if (is.null(ped)) NA_character_ else ped, run_time_min = run_time)
}

#---- Truth (simulation) ---------------------------------------------------------------------------------------------

# pullSnpHaplo() matrix (rows <id>_1 / <id>_2, alleles A = 0 / C = 1) -> ALT dosage in the VCF coding,
# markers x samples in the order of cv$markers / cv$samples
truth_alt_dosage <- function(truth_haplo, cv) {
  ids <- sub("^[^_]*_", "", cv$samples)                 # "1_27589" / "AMEL_27589" -> "27589"
  snps <- cv$markers$ID
  ok_i <- paste0(ids, "_1") %in% rownames(truth_haplo)
  ok_s <- snps %in% colnames(truth_haplo)
  out <- matrix(NA_integer_, length(snps), length(ids), dimnames = list(cv$key, cv$samples))
  cdose <- t(truth_haplo[paste0(ids[ok_i], "_1"), snps[ok_s], drop = FALSE] +
             truth_haplo[paste0(ids[ok_i], "_2"), snps[ok_s], drop = FALSE])
  ref <- cv$markers$REF[ok_s]
  if (any(!ref %in% c("A", "C"))) stop("Unexpected REF alleles: ", paste(unique(ref[!ref %in% c("A", "C")]), collapse = ","))
  alt <- ifelse(ref == "A", 1L, -1L) * cdose + ifelse(ref == "A", 0L, 2L)   # REF = A: ALT dose = C dose; REF = C: 2 - C dose
  out[ok_s, ok_i] <- alt
  if (any(!ok_i)) warning(sum(!ok_i), " samples not in the truth")
  if (any(!ok_s)) warning(sum(!ok_s), " markers not in the truth")
  out
}

#---- Summaries ------------------------------------------------------------------------------------------------------

r2 <- function(x, y) {
  ok <- !(is.na(x) | is.na(y))
  if (sum(ok) < 3 || var(x[ok]) == 0 || var(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok])^2
}

# Accuracy metrics for a set of masked cells (one row)
cell_metrics <- function(o, i, d, cls, t = NULL) {
  out <- data.table(
    n_masked       = length(o),
    n_not_imputed  = sum(is.na(i)),
    conc           = mean(i == o, na.rm = TRUE),
    conc_het       = mean((i == o)[cls == "het"], na.rm = TRUE),
    conc_hom_minor = mean((i == o)[cls == "hom_minor"], na.rm = TRUE),
    conc_hom_major = mean((i == o)[cls == "hom_major"], na.rm = TRUE),
    r2_gt          = r2(i, o),
    r2_ds          = r2(d, o))
  if (!is.null(t)) {
    err <- !is.na(t) & o != t
    out[, `:=`(conc_truth        = mean(i == t, na.rm = TRUE),
               r2_ds_truth       = r2(d, t),
               n_input_err       = sum(err),
               input_err_imputed_true = if (any(err)) mean(i[err] == t[err], na.rm = TRUE) else NA_real_)]
  }
  out
}

# All summaries of one CV run.
#   roles: named character vector, sample ID WITHOUT the FID prefix -> role (worker / queen / dpq)
#   truth: truth_alt_dosage() matrix (simulation only)
summarise_cv <- function(cv, roles = NULL, truth = NULL) {
  p_alt <- rowMeans(cv$obs, na.rm = TRUE) / 2
  maf <- pmin(p_alt, 1 - p_alt)
  ids <- sub("^[^_]*_", "", cv$samples)
  role <- if (is.null(roles)) rep(NA_character_, length(ids)) else unname(roles[ids])
  role[is.na(role)] <- "other"

  m <- which(cv$fold > 0)                                   # every observed cell, masked once
  ri <- (m - 1L) %% nrow(cv$obs) + 1L
  ci <- (m - 1L) %/% nrow(cv$obs) + 1L
  cells <- data.table(fold = cv$fold[m], marker = ri, sample = ci,
                      o = cv$obs[m], i = cv$imp[m], d = cv$ds[m],
                      tru = if (is.null(truth)) NA_integer_ else truth[m],
                      maf = maf[ri], role = role[ci])
  cells[, minor := ifelse(p_alt[marker] <= 0.5, o, 2L - o)]
  cells[, cls := c("hom_major", "het", "hom_minor")[minor + 1L]]
  cells[, maf_bin := cut(maf, maf_breaks, include.lowest = TRUE)]
  hasTruth <- !is.null(truth)

  list(
    per_fold      = cells[, cell_metrics(o, i, d, cls, if (hasTruth) tru else NULL), by = fold][order(fold)],
    pooled        = cells[, cell_metrics(o, i, d, cls, if (hasTruth) tru else NULL)],
    per_fold_maf  = cells[, cell_metrics(o, i, d, cls, if (hasTruth) tru else NULL), by = .(fold, maf_bin)][order(fold, maf_bin)],
    per_fold_role = cells[, cell_metrics(o, i, d, cls, if (hasTruth) tru else NULL), by = .(fold, role)][order(fold, role)],
    per_marker    = cells[, .(n_masked = .N, conc = mean(i == o, na.rm = TRUE), r2_ds = r2(d, o)), by = marker][
                      order(marker)][, `:=`(CHROM = cv$markers$CHROM[marker], ID = cv$markers$ID[marker],
                                            maf = maf[marker], dr2_beagle = rowMeans(cv$dr2, na.rm = TRUE)[marker])],
    per_sample    = cells[, .(n_masked = .N, conc = mean(i == o, na.rm = TRUE),
                              conc_het = mean((i == o)[cls == "het"], na.rm = TRUE)), by = sample][
                      order(sample)][, `:=`(id = ids[sample], role = role[sample])],
    input         = data.table(n_markers = nrow(cv$obs), n_samples = ncol(cv$obs),
                               missing_in_input = mean(is.na(cv$obs)), K = cv$K, seed = cv$seed,
                               beagle_min_total = sum(cv$run_time_min))
  )
}
