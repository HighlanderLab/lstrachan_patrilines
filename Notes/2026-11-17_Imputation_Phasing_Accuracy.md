# Imputation and phasing accuracy: discussion log (2026-11-17)

## 1. Are Beagle's AR2/DR2 OK without a reference panel?

- A reference panel isn't needed. AR2/DR2 are model-based estimates from Beagle's own posterior genotype probabilities.
- They are **not informative here**:
  - Beagle 4.0 `gt=` mode keeps observed calls unchanged with GP = 1,0,0. On real chr1, **0 of 47,286 observed calls were changed** and only the 214 missing (0.45%) were imputed. 148 of 190 markers have AR2 = DR2 = 1, so DR2 ≈ 1 by construction.
  - Sim NoGE has no missing genotypes, so nothing is imputed at all.
  - AR2/DR2 say nothing about **phase**, which is what steps 5–7 depend on.
  - They can't see genotyping errors, because those are passed through unchanged.
  - Calibration is shaky with strong family structure, a small sample and low-MAF markers.
- Use them only as a sanity check.

## 2. Plan: phasing accuracy at heterozygous sites, linked to the end points (simulation)

### Facts from the code
- `true_haplotypes`: `id_1` = maternal, `id_2` = paternal. Beagle coding A=0, C=1 matches the truth.
- After flipping: Route1 `$results_flipped` (phased with the reconstructed pedigree, `*_recPed`); Route2 (phased with the maternal pedigree, `*_matPed`). Rows are `<id>_maternal` / `<id>_paternal`. Flipping is done per chromosome.
- The current `check_haplotype()` (5_..._functions.R:152) scores all sites, homozygous ones included, so it is inflated. One switch shows up as about 50%.
- `8_Summarise_Haplotype_Accuracy.R`: `workingDir` is never set from args, and it only collects NoGE.
- **"True" Mendelian sampling in step 6 uses all SNPs (chip 1), while the phased values use the array SNPs**, so they can't be compared per worker. True Mendelian sampling must be recomputed on the array SNPs.

### Step 1: `5b_Phasing_Accuracy_functions.R` (per worker × chromosome)
- `n_het`: sites where the true genotype is heterozygous.
- `geno_err`: phased genotype ≠ true genotype. Counted separately and excluded from the phase metrics.
- **Switch-error rate (SER)**: orientation at heterozygous, genotype-correct sites; switches / (n_het − 1). Point flips (1 site out of line, 2 switches) are counted separately from long switches.
- **Parent-of-origin accuracy** (after flipping): share of heterozygous sites where the flipped maternal/paternal allele equals the true one.
- Chromosome class: correct (≥95%), inverted (≤5%: wrong parent-of-origin assignment), switched (in between). Thresholds are a parameter.
- `conc_all`: the old all-sites score, kept to show the inflation.
- Control checks: truth against itself gives SER = 0 and parent of origin 100%; `Route*_SimTrue` gives 100%; one inserted switch gives exactly 1 switch.

### Step 2: `5b_Phasing_Accuracy_simData.R` (per replicate, between steps 5 and 6)
- Load the truth (SP, Pop_withFathers), `4_Converting_PhasedVCF.Rdata`, `5_..._Route1/Route2.RData`.
- Score 2 GE × 2 arrays × 2 pedigrees before flipping, plus the 4+4 conditions after flipping.
- Recompute true Mendelian sampling on each array's SNPs with the true pedigree.
- Save small tables to `Pipeline/5b_Phasing_Accuracy.RData`. No need to rerun step 5.

### Step 3: rewrite `8_Summarise_Haplotype_Accuracy.R`
- Fix args, loop over replicates × GE, before and after flipping.
- Plots: SER (point flips vs long switches), parent-of-origin accuracy, chromosome classes, all-sites vs heterozygous-only. Queens as a baseline.

### Step 4: `8_Summarise_PhasingVsEndpoints_simData.R` (one row per worker)
- Mendelian sampling error = phased − true (array SNPs), for the maternal and drone-producing-queen paths.
- Patriline correct = `actual_father == assigned_father` (`Pipeline/7_Pat*.Rdata`, `worker_assignments`). For PatSis: the sister group's majority father equals the worker's own father.
- Analyses:
  - Mendelian sampling error against parent-of-origin error rate;
  - `glmer(correct ~ SER + array + GE + (1|Rep/queen))`;
  - per-condition mean SER against `avg_correct_patrilines`.
- Stratify Route1 by whether the drone-producing queen was reconstructed correctly (confounder).

## 3. Getting Beagle to correct genotyping errors

- `gt=` treats calls as certain, so errors are never corrected.
- Options:
  1. **`gl=` input**: genotype likelihoods with an assumed error ε. Tune ε in the simulation; real data could use GenCall scores.
  2. **Pre-cleaning**: set worker–queen opposite homozygotes to missing, then let Beagle impute them.
  3. **Pedigree-peeling software** (e.g. AlphaPeel): only if 1 and 2 matter.
- Caveats:
  - Not sure Beagle 4.0 uses `ped=` together with `gl=`. **Check the log.**
  - Beagle 5 has no GL input, and 4.1 (as far as I know) dropped `ped=`.
  - `maxlr` (default 5000) caps the likelihood ratio, so ε below about 2e-4 has no extra effect.
- The simulation miscall rate is only `error = 1e-4`; `sampling_error = 0.005` only creates missing genotypes. So WithGE has few real errors. Consider a scenario with 1e-3 to 5e-3.
- "GL without error" (ε = 0) is effectively the same as `gt=`. Use it only as a **mode control**:

| Run | Input | Tells you |
|---|---|---|
| A | NoGE, `gt=` | Baseline |
| B | NoGE, `gl=`, ε ≈ 0 | Effect of the mode alone (is the pedigree used?) |
| C | WithGE, `gl=`, ε sweep (1e-3, 5e-3, 1e-2, 5e-2) | Effect of error correction |

### GT → GL conversion: `Notes/gt2gl.sh`
```bash
./gt2gl.sh in.vcf(.gz) out.vcf.gz 0.01
java -jar beagle.4.0.jar gl=out.vcf.gz ped=... out=... chrom=1 ...
```
- Likelihoods are P(observed call | true genotype) in log10, in VCF order 0/0, 0/1, 1/1.
  - Called genotype: log10(1 − ε). With ε = 0.01: −0.00436.
  - Each of the other two: log10(ε/2) = −2.301.
  - Missing: `0,0,0`.
- Ratio of called to other = 0.99 / 0.005 = 198. That is what the haplotype and pedigree evidence must beat before Beagle changes a call.
- Tested on the real VCF: output looks correct.

## Next steps (pick up here)
1. Run the A/B/C Beagle test on one replicate (e.g. SimRep1, chr1) and put the Beagle `.log` files in this `Notes/` folder.
2. Check in the logs whether `ped=` is used in `gl=` mode.
3. Then implement Step 1–2 (`5b_Phasing_Accuracy_*`) to score A/B/C.

## 4. Accuracy scoring implemented (no re-phasing)

- New scripts:
  - `ScriptsApril26/5b_Phasing_Accuracy_functions.R`
  - `ScriptsApril26/5b_Phasing_Accuracy_simData.R <Rep> <workingDir>`: writes `Pipeline/5b_Phasing_Accuracy.RData`
  - `ScriptsApril26/8_Summarise_Phasing_Accuracy_simData.R <workingDir> [nRep]`: writes `Outputs_PhasingAccuracy/`
- Phase metrics are computed only at sites that are truly heterozygous and genotyped correctly: SER, point flips vs long switches, parent-of-origin accuracy after flipping, chromosome classes. Imputation is scored as imputed vs true genotype at the input-missing sites (concordance, r²), plus how many observed calls Beagle changed or corrected.
- Controls pass: truth vs truth gives SER 0; one inserted switch gives exactly 1 switch; `Route1_SimTrue` gives 100% parent-of-origin.

### Pipeline bugs found while scoring (these affect steps 5–7 results)
- **A. WithGE was phased WITHOUT a pedigree.** The WithGE PLINK files have FID `AMEL`, so the VCF samples are `AMEL_<id>`. The Beagle `ped=` files use `1_<id>`, so Beagle ignored them. WithGE recPed and matPed Beagle outputs are byte-identical. Fix: the same FID in the WithGE ped (or a `1_` prefix in the Beagle ped), then re-phase.
- **B. `Haplotype_using_pedigree()` (4_..._functions.R) attaches haplotypes to the wrong IDs.** Rows are subset in VCF order but labelled with the pedigree's ID order. Rep1: 240/252 WithGE individuals wrong, and in NoGE recPed the 4 DPQs are swapped in pairs. Route1 uses DPQ haplotypes as the sire, so Route1 NoGE is affected too. Fix: label with `rownames(Sim_all_haplo)`. `5b` scores the raw `*_AllChrs` objects instead and reports this in `label_check`.
- **B also hits the real data** (`Haplotype_using_pedigree_realData`, same pattern): in `Real_data/Pipeline/4_Converting_PhasedVCF.Rdata`, 241/243 individuals (matPed) and 245/247 (recPed) carry another individual's haplotypes (exact genotype match to a different ID in the raw Beagle output). Fixing B needs NO re-phasing: relabel in step 4, then re-run steps 5–7.
- Beagle's own logs were overwritten by the PLINK `.log` files (same prefix).
- `Route2_flipping` tie case: `assign_parent_haplo(paternal = FALSE)` still labels the haplotype paternal (`!is.null(FALSE)`), so the "random" assignment is always hap1 = paternal.
- WithGE input: ~0.5% missing and only ~0.01% wrong calls, so "WithGE" is mostly a missingness scenario.

### Results, 10 replicates (workers, heterozygous sites; `Outputs_PhasingAccuracy/`)
- Bugs A and B are present in all 10 replicates: WithGE has 229–242 mislabelled individuals; NoGE recPed has 2–4 mislabelled DPQs. Controls pass in every replicate.

| SER (mean ± SD) | 2k | 50k |
|---|---|---|
| NoGE matPed | 2.76 ± 0.27% | 0.091 ± 0.006% |
| NoGE recPed | 6.12 ± 0.95% | 0.017 ± 0.002% |
| WithGE (no pedigree, bug A) | 2.62 ± 0.17% | 0.140 ± 0.009% |

- Parent-of-origin accuracy after flipping (Rep1 only, the only replicate with step 5 locally): NoGE matPed 96.2% at 2k / 99.2% at 50k; 80% / 96% of chromosomes have no switch. Route1 and WithGE flipped values are not valid (bug B).
- Imputation (WithGE, 0.5% missing): concordance 95.0% at 2k and 99.6% at 50k. Beagle never changed an observed call, so genotyping errors are never corrected.
- Interpretation: at 2k, the reconstructed pedigree (DPQ as "father") doubles SER compared with the maternal pedigree or no pedigree. At 50k, it gives the lowest SER.

## 5. Imputation accuracy by 10-fold masking cross-validation

- Why: AR2/DR2 are close to 1 by construction (section 1), and the real data has no truth. Masking observed calls and imputing them back gives an empirical accuracy for the real data too.
- How: every observed call is assigned to one of 10 folds, balanced within each individual. For each fold, mask it, re-run Beagle 4.0 exactly as in step 3 (same options, per chromosome) and compare the imputed genotype with the hidden call. After 10 folds every observed call has been imputed once.
- The masks depend only on Rep × GE × array (and the seed), so matPed, recPed and noPed are scored on identical cells (paired comparison). `noPed` is the baseline.
- Scripts:
  - `ScriptsApril26/3b_Imputation_CV_functions.R`
  - `ScriptsApril26/3b_Imputation_CV_simData.R <Rep> <workingDir> <softwareDir> <GE> <Array> <Ped> [nFolds seed nthreads keepTmp]`
  - `ScriptsApril26/3b_Imputation_CV_realData.R <workingDir> <softwareDir> <Ped> [nFolds seed nthreads keepTmp]`
  - `ScriptsApril26/8_Summarise_Imputation_CV.R <workingDir> [nRep]` writes to `Outputs_ImputationCV/`
  - sbatch: `3b_Imputation_CV_simData_sbatch(_loop).sh` (120 jobs), `3b_Imputation_CV_realData_sbatch(_loop).sh` (3 jobs)
- Metrics: concordance (overall, het, hom minor/major), genotype and dosage r², by MAF class and role, Beagle DR2 vs empirical r² per marker. Simulation only: concordance with the truth, and for WithGE input errors, how often the imputed genotype equals the truth.
- Jobs can be resumed: each finished fold is saved as `tmp_<cond>/fold<k>.rds`. Beagle logs are kept in `Outputs/ImputationCV/logs/<cond>/`.
- Tested locally with a stand-in for Beagle (no Beagle jar on this machine): masking, matching, truth coding (NoGE input = truth at all 312,984 calls) and the summary script. **Not yet run with real Beagle.**
- **Bug A also affects the real data:** the VCF samples are `AMEL_<id>`, but `Real_Data_pedigree_Beagle.csv` has `"<id>"` (with quotes) and `Alpha_pedigree_Real_Beagle.txt` has `<id>`, so the real data was phased without a pedigree. `3_RunBeagle_realData.R` is not fixed yet. The CV writes its own pedigree files with `write_beagle_ped(drop_missing = TRUE)`: it drops 37 (matPed) / 6 (recPed) pedigree individuals that are not in the VCF.
