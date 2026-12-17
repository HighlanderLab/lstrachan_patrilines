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
  - `Scripts/5b_Phasing_Accuracy_functions.R`
  - `Scripts/5b_Phasing_Accuracy_simData.R <Rep> <workingDir>`: writes `Pipeline/5b_Phasing_Accuracy.RData`
  - `Scripts/8_Summarise_Phasing_Accuracy_simData.R <workingDir> [nRep]`: writes `Outputs_PhasingAccuracy/`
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
  - `Scripts/3b_Imputation_CV_functions.R`
  - `Scripts/3b_Imputation_CV_simData.R <Rep> <workingDir> <softwareDir> <GE> <Array> <Ped> [nFolds seed nthreads keepTmp]`
  - `Scripts/3b_Imputation_CV_realData.R <workingDir> <softwareDir> <Ped> [nFolds seed nthreads keepTmp]`
  - `Scripts/8_Summarise_Imputation_CV.R <workingDir> [nRep]` writes to `Outputs_ImputationCV/`
  - sbatch: `3b_Imputation_CV_simData_sbatch(_loop).sh` (120 jobs), `3b_Imputation_CV_realData_sbatch(_loop).sh` (3 jobs)
- Metrics: concordance (overall, het, hom minor/major), genotype and dosage r², by MAF class and role, Beagle DR2 vs empirical r² per marker. Simulation only: concordance with the truth, and for WithGE input errors, how often the imputed genotype equals the truth.
- Jobs can be resumed: each finished fold is saved as `tmp_<cond>/fold<k>.rds`. Beagle logs are kept in `Outputs/ImputationCV/logs/<cond>/`.
- Tested locally with a stand-in for Beagle (no Beagle jar on this machine): masking, matching, truth coding (NoGE input = truth at all 312,984 calls) and the summary script. **Not yet run with real Beagle.**
- **Bug A also affects the real data:** the VCF samples are `AMEL_<id>`, but `Real_Data_pedigree_Beagle.csv` has `"<id>"` (with quotes) and `Alpha_pedigree_Real_Beagle.txt` has `<id>`, so the real data was phased without a pedigree. `3_RunBeagle_realData.R` is not fixed yet. The CV writes its own pedigree files with `write_beagle_ped(drop_missing = TRUE)`: it drops 37 (matPed) / 6 (recPed) pedigree individuals that are not in the VCF.

## 6. Bug B fixed (2026-11-18)

- `4_Converting_PhasedVCF_functions.R`: in `Haplotype_using_pedigree()` and `Haplotype_using_pedigree_realData()`, `all_ids <- rownames(Sim_all_haplo)`, so each row is named after the individual it holds (before: pedigree order attached to rows in VCF order).
- Tested against the raw Beagle output: SimRep1 2k (NoGE/WithGE × matPed/recPed) and Real matPed/recPed, all rows match their own ID, no duplicate names.
- What was wrong before the fix:
  - Sim WithGE (all reps): 229–242 of ~248 individuals mislabelled; workers carried a sister's haplotypes (same colony), queens correct.
  - Sim NoGE recPed: 2–4 DPQs swapped in pairs; workers and queens correct. Affects Route 1 (DPQ used as sire). NoGE matPed (Route 2) was correct.
  - Real matPed/recPed: 241/243 and 245/247 mislabelled; 200 workers carried a worker from another colony, 7 of 8 queens wrong.
- Same positional-naming pattern in `7_DeterminingPatrilines_PatFatSis_Route1/2_simData.R` (father haplotypes named with sorted IDs). It was correct in practice (PopMerged is in ID order), but now names come from the rows: `sub("_1$", "_paternal", rownames(father_haplotypes_1))`.
- To redo: steps 4–8 for all reps and the real data (no re-phasing needed for B). WithGE and the real data also need step 3 again for bug A.

## 7. Bug A fixed for the real data (2026-11-18)

- `3_RunBeagle_realData.R` now writes both Beagle pedigree files with `write_beagle_ped(..., drop_missing = TRUE)` (IDs `AMEL_<id>`, 37 matPed / 6 recPed individuals not in the VCF dropped). The maternal file is now `Data/Real_Data_pedigree_Beagle.txt` (was `.csv`; the old awk also skipped the first data row). Beagle logs are kept as `*.beagle.log` before PLINK overwrites `<base>.log`.
- Checked with Beagle 4.0 on chr 16 (65 markers, 250 samples):
  - old maternal file: 250 singles, 0 duos, 0 trios (pedigree ignored)
  - new matPed: 7 singles, 235 duos
  - new recPed: 3 singles, 120 duos, 115 trios
- Real data must be re-run from step 3.

## 8. Full pipeline review (2026-11-18, four parallel reviewers + spot checks)

Working checklist with status and fix order: `2026-11-19_Pipeline_Fix_List.md`.

Affects results:
- Real step 1 (`1_PreparingData_realData.R:94,124`): PLINK writes Slov_fM.ped in chr/pos-sorted order, then the script overwrites Slov_fM.map in the original order → only 4/3563 markers labelled correctly (verified independently). All real phasing and steps 3–8 run on scrambled marker positions; parentage tools unaffected.
- Sim maps: bp = site index (1..3200), cM in col 3; Beagle gets no `map=` → treats chromosomes as ~0.003 cM (verified file; effect on phasing not tested). Real uses bp with default 1 cM/Mb.
- Real QC `--mind 0.1` drops DPC B0003549 → 125/240 real workers have no sire in recPed.
- Step 7 clustering: PatSis groups never merge (worker can sit in 2 groups; verified in code, `7_..._functions.R:446-451`); PatFatSis groups unmatched workers only in pairs (`:153-174`).
- Step 6 MS metric (signed mean deviation) cannot distinguish correct vs swapped assignments; step 6 rerun crashes in plotting after saving Route1 only; on-disk values are sums (old code), not means.
- Real Route1 vs Route2 cluster different worker sets (115 vs 235); Route1 per-worker denominator wrong.
- SimTrue fat0.9 fails in 8/10 reps and is silently averaged over 2.

Will break or skew the rerun:
- `5_..._simData.R:208` sets Worker_pedigree$dpc <- 0 then save.image → step 6 Route1 True will fail.
- 5b loads `5_..._Route1/2.RData` (only SimRep1 has them) → flipped stage scored for Rep1 only.
- Route1 tie checks: `5_..._functions.R:467` and `:739` duplicate the line above (should be score_2 > score_4); power-mean score overflows to Inf (L^L) → ties → stop().
- step-8 sbatch calls a non-existent script; Complete_pipeline_sbatch.sh covers steps 0–2 only; step-7 loop has NoGE commented out.

Reproducibility (current sim data fine, re-running from scratch is not):
- Step 0 line 90 quickHaplo overwrites the realistic founders; local paths at 146–147.
- `2_AlphaAssign_realData.R:76-77` potential-father list overwritten (current recPed used the correct older file); nOffspring NULL; Real_Alpha_df built from the sim worker count.
- 2k array not nested in 50k; effective sizes after QC ~1.2k and ~35k (real 1648).
- Sequoia sim vs real set up differently (DPC sex coding, module); KING sim counts pairs not workers.

Observation: at 2k, Beagle with a pedigree gives higher SER than without (recPed 6.1%, matPed 3.0%, no ped 2.7%); may relate to the missing genetic map — recheck after fixing it.

## 9. Fixes from the review, session 2026-11-19

Tracked in `2026-11-19_Pipeline_Fix_List.md` (see "STOPPED HERE" at the top).
- Item 1 fixed: `1_PreparingData_realData.R` now renames chromosomes in PLINK's own `Slov_fM.map` (keeps PLINK's chr/pos order) with `stopifnot` checks. Rerunning line 94 locally gave a `.ped` identical to the one on disk; the old map matched its column order for only 4/3563 markers.
- Item 3 re-diagnosed and fixed: the removed DPC B0003549 does not explain the 125 sireless workers (no worker is genotype-compatible with it). QC now runs `--geno 0.1 --maf 0.01` then `--mind 0.1` (1658 markers, 284 samples; 4 removed instead of 8).
- New item 3b: 25 workers assigned to B0003552 (+3 to B0003550) are probably false (OH ~4%, AlphaAssign scores 15–~100 vs >250). Decision: keep AlphaAssign's threshold, discuss in the paper.
- AlphaAssign score (likelihood runtype), worked out from the `.sires` columns: if "sire" is the best hypothesis, score = log-likelihood margin over the runner-up; otherwise score = exp(estSire − best) < 1. Chosen threshold on these data lies between 9.0 and 9.4.
- Item 13 moved up: must be fixed before rerunning real step 2. New check 16 after that rerun.


## 10. Session 2026-11-20: fixes from the review, decisions, findings

Status per item and the resume point: `2026-11-19_Pipeline_Fix_List.md` ("STOPPED HERE (2026-11-20)"). Test scripts: `2026-11-20_test_scripts/`.

Decisions by the user:
- Item 5 (step 6): report the **mean absolute deviation (MAD)** of the assigned haplotype from the parent average (in `*_Mendelian`), plus the **opposing rate** = markers where the parent is homozygous and the haplotype has the other allele / parent-homozygous markers (stored as counts). The signed mean is no longer computed.
- Item 4: PatSis and PatFatSis groups merge (single linkage / connected components).
- Item 15: KING counts workers in sim and real; Sequoia uses the same settings in sim and real (DPCs Sex = 2, Module "par", default Err = 1e-4 = simulated error rate) and the same genotype file as AlphaAssign.
- Item 14: arrays are not nested (step 1 resamples from step 0's chips by index); keep the data, no rerun, describe arrays as independently sampled.
- Deferred: item 2 (Beagle genetic map; remind the user) and item 6.

Why the signed mean (old step 6) is uninformative: per marker d = haplotype allele − parent average ∈ {0, ±0.5, ±1}. E[d] = p(father side) − p(mother side) = 0 for a correct and for a swapped haplotype. Rep 1 true haplotypes, swapped: opposing sites are skewed (+3,477 vs −2,778 per worker, allele 1 mostly the rarer allele), but heterozygous sites skew the other way (44% vs 56% carry 1, ≈ −762) and cancel it; signed mean −0.0012 (correct −0.0001), per-worker ranges overlap. MAD = 0.5 × parent-het share + opposing share; its baseline depends on parent heterozygosity / marker set (0.124 all sites vs 0.176 at 50k), hence the opposing rate alongside it.

Findings:
- Paternal haplotypes in the current step-4/5 outputs (Rep 1 WithGE 50k) match the worker's own true haplotypes only ~0.76 (maternal ~0.82), while true paternal = father haplotype exactly: workers carry a sister's haplotypes = bug B (fixed 2026-11-18, not rerun). This explains the ~10% paternal opposing rate (bimodal: sister's father from same vs other DPC) and step 7 matching 0–4/90 workers to the true father. Recheck after rerunning steps 4–5.
- Power mean overflow (item 10): 2k never overflows; at 50k 3,827/3,840 (NoGE) and 3,161/3,840 (WithGE) worker×chromosome tests have an Inf score. Log-space version written, not applied (test pending).
- Step 7 was slow because of pairwise R loops; now matrix products (identical values).
- SimTrue fat0.9 failed because brother drones of one DPC are >90% similar (multiple fathers matched → stop()); now best match.
- KING sim summary counted pairs (e.g. 126% "correct" for WithGE SNP1); now workers. Real: 56/238 workers matched, none to more than one DPC.
- Real Sequoia with the new settings (current, old-QC files): 48/235 workers get a sire, all 48 agree with AlphaAssign, none assigned to B0003552 (supports item 3b).
- Arrays after QC: 2k 1,177–1,253 (mean 1,215), 50k 34,446–35,670 (mean 35,128); real 1,658. No `set.seed` in sim steps 0–1.

## 11. Real-data imputation CV (step 3b) results, 2026-11-24

- Run on the cluster with the new step-1 QC and `map=` (real map, ~4,954 cM): matPed/recPed results 10:02, noPed 10:11. 253 samples × 1,642 markers, 0.65% missing in the input, 412,727 masked cells (same cells for all three pedigrees). No cells left unimputed.
- Sim 3b ✅ all 120 jobs (submitted 11-24 10:10, all "Done"). 3b reads the unphased QC VCF and runs Beagle itself, so it does not depend on step-3 output.
- Concordance, mean over 10 folds (fold SD 0.001–0.002):

  | Ped | conc | het | hom minor | hom major | r² dosage |
  |---|---|---|---|---|---|
  | noPed | 0.938 | 0.880 | 0.814 | 0.972 | 0.846 |
  | matPed | 0.907 | 0.834 | 0.663 | 0.956 | 0.786 |
  | recPed | 0.848 | 0.739 | 0.460 | 0.924 | 0.666 |

- **The pedigree makes imputation worse**, in every fold (paired differences: matPed − noPed −0.03, recPed − noPed −0.09). The drop is the same for workers assigned to well-supported sires (B0003548: noPed 0.954 → recPed 0.831; B0003551 0.938 → 0.843) and to doubtful B0003552 (0.949 → 0.828), and also hits workers without a sire (0.936 → 0.867) and the queens (0.948 → 0.837). So it is not caused by the doubtful 3b assignments. Errors grow in all directions (≈2.5× more 0↔1 and 1↔2 errors), not a bias towards hets. Beagle read the pedigree as expected (recPed: 4 singles / 119 duos / 118 trios).
- Accuracy falls with MAF (noPed: 0.99 at MAF ≤ 0.01, 0.88 at 0.3–0.5).
- Beagle's DR2 is over-optimistic: median per-marker DR2 0.99 (noPed) vs empirical dosage r² 0.81; correlation between them 0.73 (matPed 0.59, recPed 0.54).
- 4 samples not in the pedigree (B0003746–B0003749) impute poorly under all pedigrees (conc ~0.70, het ~0.40).
- Open: why the pedigree hurts. Possible causes: how Beagle 4.0 handles parents with many offspring (12 queens, 4 DPCs as parents of all workers) and haplodiploid transmission (DPC queen as "father").
- **Sim 3b confirms it** (mean over 10 reps; every rep worse with a pedigree):

  | GE | Array | noPed | matPed | recPed |
  |---|---|---|---|---|
  | NoGE | 2k | 0.942 | 0.905 | 0.802 |
  | NoGE | 50k | 0.997 | 0.993 | 0.990 |
  | WithGE | 2k | 0.942 | 0.903 | 0.797 |
  | WithGE | 50k | 0.997 | 0.992 | 0.990 |

  - Real (1,642 markers) matches sim 2k (~1,215 markers) closely: noPed 0.938 vs 0.942, matPed 0.907 vs 0.905, recPed 0.848 vs 0.80.
  - matPed is the TRUE maternal pedigree in the sim and still hurts → this is how Beagle 4.0 uses the pedigree, not wrong assignments.
  - Hit hardest: queens (parents of many workers) at 2k: noPed 0.99 → matPed 0.81 / recPed 0.82. DPQs drop only under recPed (0.986 → 0.907), i.e. when they are listed as parents.
  - Concordance with the hidden call ≈ concordance with the truth (WithGE 2k noPed 0.9419 vs 0.9420), so the masked-call CV is a valid proxy for the real data.
  - Masked WithGE input errors are imputed to the true genotype in 91.6% (2k noPed) / 99.6% (50k noPed) of cases.

## 12. No-pedigree phasing added to the sim pipeline (2026-11-25)

- Why: step 3b showed the pedigree lowers imputation accuracy, but phasing was never run without a pedigree (the earlier "no pedigree" SER numbers in section 4 were WithGE under bug A). To score phasing with vs without the pedigree, a noPed Beagle run is needed.
- `3_RunBeagle_simData.R`: optional 5th argument `pedTypes` (comma-separated `matPed,recPed,noPed`, default all three). noPed = same Beagle call and `map=`, no `ped=`; output `SNP_<n>_<GE>_PHASED_noPedigree_chr<i>`. The PLINK conversion at the end only touches the pedigrees phased in that run.
- `4_Converting_PhasedVCF_simData.R`: also reads `noPedigree` → `<GE>_SNP<n>_noPedigree_AllChrs`. No `*_PhasedHaplotypes_*` object for noPed (not used in steps 5–7).
- `5b_Phasing_Accuracy_simData.R`: `noPed` scored at the "phased" stage (SER etc.) and for imputation; no label check and no flipped stage (no parent-of-origin without a pedigree).
- `8_Summarise_Phasing_Accuracy_simData.R`: third level "No pedigree" (grey) in tables and the SER plot; parent-of-origin / chromosome-class plots unchanged (no noPed rows). Tested on Rep 1's old 5b file with fake noPed rows: runs, plots OK.
- sbatch: `3_RunBeagle_simData_sbatch_loop.sh [peds]` (default all; `noPed` adds only the new runs; job name/file carry the ped tag); new `5b_Phasing_Accuracy_simData_sbatch(_loop).sh` and `8_Summarise_Phasing_Accuracy_simData_sbatch.sh`; step-4 time limit 1 h → 3 h (it now reads 6 instead of 4 sets).
- Run order on the cluster (sim): `bash 3_RunBeagle_simData_sbatch_loop.sh noPed` → `4_Converting_PhasedVCF_simData_sbatch_loop.sh` → `5_Haplotype_ParentAssignment_simData_sbatch_loop.sh` → `5b_Phasing_Accuracy_simData_sbatch_loop.sh` → `sbatch 8_Summarise_Phasing_Accuracy_simData_sbatch.sh`. Step 4 is stale in all reps (April/May); step-5 Route files exist only in Rep 1 (May) and 5b stops without them.

## 13. Sim 5b rerun (2026-11-30) — first results with the bug A/B fixes, `map=` and noPed

- All 10 jobs finished 11-30 12:11, empty `.err`. Every rep: Beagle saw the pedigree (`ped_ids_in_vcf` = 1), step-4 objects carry the right IDs (0 wrong labels; 252 recPed / 248 matPed), all controls pass. 200/200 rep × condition × stage combinations, 240 workers each, no NA. Flipped-stage SER = phased-stage SER exactly (step 5 swaps whole chromosomes, so switches don't change) — as expected.
- Worker switch-error rate, % (mean over 10 reps [range]); NoGE / WithGE nearly identical:

| Array | noPed | matPed | recPed |
|---|---|---|---|
| 2k NoGE | 2.58 [2.35–2.87] | 2.76 [2.31–3.16] | 6.12 [4.79–7.44] |
| 2k WithGE | 2.62 | 2.89 | 6.40 |
| 50k NoGE | 0.15 [0.14–0.17] | 0.09 | 0.02 |
| 50k WithGE | 0.14 | 0.10 | 0.02 |

- Parent-of-origin after step 5 (% het sites, workers): 2k matPed (Route 2) 96.8, recPed (Route 1) 91.4; 50k matPed 99.2, recPed 99.9 (WithGE the same within 0.2).
- **The genetic map did not fix the 2k pattern** (before: recPed 6.1, matPed 3.0, no ped 2.7): at 2k the reconstructed pedigree doubles the SER and no pedigree is best; at 50k the pedigree helps (recPed 0.02 vs noPed 0.15). → At 2k, noPed phasing + step-5 labelling could beat recPed phasing; argument for adding noPed to steps 4–8.
- Step-8 phasing summary (`Outputs_PhasingAccuracy/`) not yet rerun (still 11-17).

## 14. noPed added to step 5 and 5b (2026-11-30; noPed step 5 submitted 11-30)

- `5_Haplotype_ParentAssignments_functions.R`: `Route1_flipping()` / `Route2_flipping()` get a `phasing` argument (defaults `"recPed"` / `"matPed"` = previous behaviour, real data unchanged); the haplotype object is `get(paste0(<Data_type>, "_PhasedHaplotypes_", phasing))` instead of hard-coded. Backup of the old file: session scratchpad only.
- New `5_Haplotype_ParentAssignments_noPed_simData.R` (runs on its own after the main step 5, does not touch its outputs): builds `<GE>_SNP<arr>_PhasedHaplotypes_noPed` from the step-4 `*_noPedigree_AllChrs` with the step-4 `Haplotype_using_pedigree()` (IDs taken from the recPed file = all 252: 240 workers, 8 queens, 4 DPCs in every condition, Rep 1 checked; script stops if any needed ID lacks two haplotypes), then Route 1 noPed (noPed phasing + recPed `_filtered` for the assignment) and Route 2 noPed (noPed phasing + `Worker_pedigree_matPed`), 2k/50k × NoGE/WithGE, no SimTrue. Output `Pipeline/5_Haplotype_ParentAssignments_noPed.RData` (Route1/2_<GE>_SNP<arr>_noPed, the noPed haplotype objects, the pedigrees); checkpoint save after Route 1.
- sbatch: `5_Haplotype_ParentAssignment_noPed_simData_sbatch.sh` (16 GB, 12 h; main step 5 took ~6 h incl. SimTrue) + `_loop.sh`.
- Next: 5b flipped stage + label check for noPed; then steps 6–8.
- **5b extended (2026-11-30):** loads `Pipeline/5_Haplotype_ParentAssignments_noPed.RData` (stops if missing). noPed now also gets a label check (`compare_labels` of the noPed step-5 haplotype objects vs Beagle's raw output; `ped_ids_in_vcf` = NA) and a flipped stage for **both routes** (Route1_<GE>_SNP<arr>_noPed, Route2_..._noPed). `phase_acc` has a new `Route` column (NA before flipping; Route1/Route2 after). Loop body now one path for all three phasings.
- **Step 8 phasing summary:** groups by `Route` too (per-rep and summary tables); 5b files without `Route` still work (recPed flipped → Route1, matPed → Route2). Parent-of-origin plot: rows = route, colour = phasing; chromosome-class plot: columns = array × route, only the phasings each route has. Tested in the scratchpad on the current 10 5b files (same numbers as section 13) and on fake new-format files with noPed flipped rows: no warnings, plots OK.
- Run order once the noPed step 5 has finished in all reps: `5b_Phasing_Accuracy_simData_sbatch_loop.sh` → `sbatch 8_Summarise_Phasing_Accuracy_simData_sbatch.sh`.
- **Status 2026-12-01 08:10: noPed step 5 did NOT finish.** All 10 reps: Route 1 noPed done and saved (checkpoint RData 11-30 16:57–17:13, 14 objects). Route 2 noPed: NoGE 2k + WithGE 2k done, NoGE 50k stopped at worker 130–189 of 240; nothing saved for Route 2. All 10 `.out` stopped at 11-30 18:08:09–18:08:20, at the same time as the Colony SNP5 logs (18:04–18:07), with nothing written to the `.err` files (no OOM, time-limit or cancel message) → probably a problem on the cluster, not the script. Timing: Route 1 ~4 h 10 min (2k ~3.5 min per condition; NoGE 50k ~1 h 45 min, WithGE 50k ~2 h 20 min); Route 2 50k ~1.5 h per condition → whole job ~7–7.5 h (12 h limit OK).
- **Rerun 2026-12-01:** the full noPed step 5 was resubmitted at 08:38 but ran ~2× slower than on 11-30 (2k 8–9 min per condition; NoGE 50k ~3 h 10 min projected), so Route 2 would not have finished within 12 h; cancelled at 11:44, before the Route-1 checkpoint (the 11-30 noPed RData files are untouched). Script change: optional 4th argument `routes` = `both` (default) | `Route2`. With `Route2` it rebuilds the inputs, loads the four `Route1_*_noPed` from the existing output, stops if any is missing or if the rebuilt noPed haplotypes / `Rec_pedigree_*_filtered` are not `identical()` to the saved ones, then runs only Route 2. The output is now saved after every condition (both routes). New wrappers: `5_Haplotype_ParentAssignment_noPed_Route2_simData_sbatch.sh` (24 h) + `_loop.sh`. Tested the skip-Route-1 branch in the scratchpad on rep 1's real noPed RData: Route 1 loaded unchanged, checkpoint keeps all objects, and it stops correctly when an input differs, a Route-1 object is missing, or the argument is wrong.

## 15. Route 1 on the matPed phasing (2026-12-01)
- Goal: compare noPed / matPed / recPed under Route 1 (dam + reconstructed sire for the assignment). Before this, Route 1 existed only for recPed (main step 5) and noPed (noPed step 5); matPed had only Route 2. Decided not to run the full grid (Route 2 on recPed).
- New script `5_Haplotype_ParentAssignments_matPed_Route1_simData.R` (Rep, workingDir, softwareDir) → `Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData`, saved after every condition. The step-4 `*_PhasedHaplotypes_matPed` objects lack the 4 DPCs Route 1 uses as sires (the maternal pedigree file has sire = 0, so `Haplotype_using_pedigree` takes no DPCs: 248 IDs). They are rebuilt from the same `*_matPedigree_AllChrs` with the reconstructed-pedigree file (252 IDs; checked that the matPed VCFs contain all of them in reps 1 and 7), and the script stops unless the rows of the 248 shared IDs are `identical()` to step 4's (`convert_genotypes` works value by value, so extra rows cannot change them). Kept as a separate script because the noPed Route-2 jobs were running from the noPed script (Rscript reads the script while it runs).
- Wrappers: `5_Haplotype_ParentAssignment_matPed_Route1_simData_sbatch.sh` (16 GB, 24 h) + `_loop.sh`. Expected ~4 h per rep at 11-30 speed (Route 1 noPed took 4 h 10 min).
- 5b: loads the new file (stops if missing); matPed now gets a flipped stage for both routes (Route 1 from the new file, Route 2 from the main step 5); matPed label_check now uses the rebuilt objects (a superset of step 4's with identical shared rows, so it also covers the DPCs). Parses; not run (needs the new outputs).
- Step 8: no change needed (groups/plots by route already). Tested in the scratchpad with fake 5b files that have matPed Route-1 rows: no warnings, 20 flipped rows in the summary (Route 1: 3 phasings, Route 2: 2), parent-of-origin and chromosome-class plots OK.
- Run order: noPed Route-2 jobs (running since 12-01 11:48) and `bash 5_Haplotype_ParentAssignment_matPed_Route1_simData_sbatch_loop.sh` can run at the same time (different output files) → when both have "Done" in all 10 reps: `bash 5b_Phasing_Accuracy_simData_sbatch_loop.sh` → `sbatch 8_Summarise_Phasing_Accuracy_simData_sbatch.sh`.
- **Ran 2026-12-03:** submitted ~19:13, all 10 reps "Done" 22:42–22:52 (~3.5 h each: 2k ~4 min per condition, NoGE 50k ~1 h 40 min, WithGE 50k ~1 h 40 min). Rebuilt matPed objects 248 → 252 IDs, shared rows identical in all 4 conditions × 10 reps; 12 objects saved; `.err` only package messages. Next: 5b loop → step 8.

## 16. 5b + step-8 phasing summary rerun; Route 1 matPed/noPed added to steps 6–8 (2026-12-04)

- 5b (all 10 reps, 09:21–09:27) and step-8 phasing summary (09:34) ✅, `Outputs_PhasingAccuracy/` updated. Route 1 after step 5, workers, mean of 10 reps — parent-of-origin % het sites (SER %): 2k NoGE recPed 91.4 (6.12), matPed 96.8 (2.76), noPed 96.4 (2.58); 50k NoGE recPed 99.9 (0.017), matPed 99.2 (0.091), noPed 93.9 (0.150). WithGE within ~0.5. Route 2 gives the same PoO as Route 1 for the same phasing (matPed 96.8 / 99.2, noPed 96.4 / 93.9). → at 2k the recPed phasing is worst; at 50k noPed is clearly worse (chromosome-level phase, chr_correct 0.78 vs 0.97–1.0).
- User (2026-12-04): add Route 1 on matPed and noPed to steps 6–7 (Route 2 stays matPed only; noPed Route 2 exists in step 5 but is not carried forward).
- Step 6 sim: after Route 1 recPed, loads `Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData` and `..._noPed.RData` each into its own environment (so the rebuilt matPed haplotypes with DPCs don't replace the main step-5 objects) and runs `calculate_gametic_relatedness_R1` with that file's `Route1_<GE>_SNP<arr>_<ped>$results_flipped` + `<GE>_SNP<arr>_PhasedHaplotypes_<ped>` and the main file's `Rec_pedigree_*_filtered` (stops if the extra file's pedigree differs, or a file/object is missing). New column `Pedigree` (True / recPed / matPed / noPed) in `Route1_Mend_Sim.Rdata` and `Route2_Mend_Sim.Rdata` (Route 2 = matPed); `Phasing` labels unchanged. Extra plots `Route1_matPed.png`, `Route1_noPed.png`.
- Step 7 sim: Route 1 scripts (PatSis, PatFatSis) take an optional 6th argument `recPed` (default) | `matPed` | `noPed`; new helper `route1_step5_input()` in `7_DeterminingPatrilines_functions.R` (same separate-environment loading + pedigree check). Outputs `Pipeline/7_<PatType>_<GE>_SNP<arr>_Route1_<matPed|noPed>.Rdata`; recPed names unchanged. Wrappers: `_PHASING_` in job name and as 6th arg; `7_DeterminingPatrilines_simData_loop.sh` submits 360 jobs (Route 1 × 3 phasings + Route 2, 320, plus 40 SimTrue).
- Step 8: patriline summary reads 36 step-7 results per rep (table `step7_runs`), adds `Route` + `Pedigree` columns, groups/merges by them, plot columns R1 recPed / R1 matPed / R1 noPed / R2 matPed (SimTrue under R1 recPed and R2 matPed as before), width 2800. MS summary groups by `Pedigree`, rows Route1_recPed / Route1_matPed / Route1_noPed / Route2_matPed, `Opposing_rate_summary.csv` gets `Pedigree`; stops if step-6 files lack `Pedigree`. **The MS summary also reads real step 6 (still May, old format) → needs real step 6 rerun first.**
- Tested in the scratchpad on a tiny fake rep (no SimRep workspace loaded): step 6 end-to-end (each phasing's workers have 0 opposing alleles vs their own phasing's parents → right objects paired; the step-4 matPed object without DPCs is not used), loader (right objects for all 3 phasings, main workspace untouched, stops on bad arg / differing pedigree / missing file), loop dry run (360 unique job names, no leftover placeholders), both step-8 summaries on fake 10-rep outputs (per-phasing values kept apart, long tables exactly 3 × rows → no cross-join, plots OK).
- To run: `bash 6_Checking_Gametic_MS_simData_sbatch_loop.sh` and `bash 7_DeterminingPatrilines_simData_loop.sh` (independent) → step-8 patriline summary; MS summary after real step 6.
- **Step 7 sim ran 2026-12-04 ✅:** all 360 jobs ran in parallel 10:12:38–10:18:02 (5.4 min wall). Every `.out` ends "Done", every `.err` empty; 36 new `7_Pat*.Rdata` per rep (rep 1 also has the old stray `7_PatFatSis_WithGE_SNPNoGE_Route1.Rdata`, ignored by step 8). Per job: PatSis 2–3 min, PatFatSis 2.5–5 min (SimTrue slowest, ~5 min); matPed/noPed jobs ~10 s slower than recPed (extra file). All threshold runs succeeded (5 per PatSis, 15 per PatFatSis file); all 240 workers clustered in every sim condition, also Route 1 (every sim worker has an AlphaAssign sire). June step 7 took hours per job → the matrix-product similarity (section 10 / item 4) works.
- Step 6 sim (submitted with step 7, 10:12): rep 1 had done Route 1 recPed (True + 4 data sets) by ~10:22 → ~2 min per data set, so ~40 min per rep in total (May: ~12 min per data set).
- **Step-8 patriline summary ran 2026-12-04 10:28 ✅** → `Patriline_determination_PatSis.png`, `Patriline_determination_PatFatSis.png`, `PatSis_summary.csv`, `PatFatSis_summary.csv` (project root; per rep `SimRepN/Outputs/PatrilineDetermination/`). Log warnings "Removed 30 / 90 rows" = Patriline/DPQ is NA for Route 2 and SimTrue (no reconstructed pedigree) — expected, as before. Headline (NoGE, mean of 10 reps): PatSis % of true nPatrilines at sister threshold 0.9 = 100 for every route/phasing (True 94); at 0.95 = 100 except R1 recPed 2k 145 (oversplits); 1.0 ≈ 229 (R1 recPed 50k 181); 0.75 ≈ 10. PatFatSis (sis 0.9): % workers to the true father = 98–100 at father threshold 0.9/0.95 for every route/phasing; at father threshold 1.0 only 0–2 (exact identity rarely reached) except R1 recPed 50k 56 (WithGE lower, max NoGE–WithGE difference 21 points); nPatrilines 100 in all. → at usable thresholds the phasing pedigree barely matters for patriline determination in the sim; it shows only at strict thresholds.

## 17. Colony SNP5 full likelihood without inbreeding (2026-12-04)
- User: run Colony SNP5 full likelihood without inbreeding **in addition to** the pairwise SNP5 run (pairwise stays in Data/Colony with SNP1–4 settings and is what the processing reads). Details and tests: checklist, Colony SNP5 bullet ("Added 2026-12-04"). To run: `bash 2_Colony_simData_SNP5_FL_noInbreeding_sbatch_loop.sh` (20 jobs, 200 h); independent of `bash 2_Colony_simData_SNP5_sbatch_loop.sh` (pairwise). Evidence on runtime: July (inbreeding + female monogamy) NoGE 6.2 h / WithGE 61 h; Nov (inbreeding + polygamy both) > 160 h unfinished → female polygamy (needed: queens mate with several DPCs) is the likely cost; dropping inbreeding may not be enough. PairwisePaternity appears in the first minutes, so a timed-out run still leaves it (but no BestConfig / timing row).

## 18. Real-data MAF (2026-12-04)
- Plot `Real_data/Outputs/MAF/Real_MAF_histogram.png` (script `Plot_MAF_realData.R` there; frequencies `Slov_fM_QC_allSamples.frq` = PLINK `--freq --nonfounders` on `Data/Slov_fM_QC`, 253 samples × 1,658 markers). Median MAF 0.16, mean 0.19; skewed to rare alleles (0.01–0.1: 540 markers), flat ~20–30 per 0.01 bin above 0.25.
- **Finding (not fixed, for the user to decide):** PLINK 1.9 computes frequencies — incl. the step-1 `--maf 0.01` filter — from **founders only** unless `--nonfounders`. The real `.fam` lists mothers only for the workers of B0003350, B0003389, B0003436 (89 workers), so "founders" = an arbitrary 198/288 (pre-QC) or 164/253 (final) samples. And the MAF filter runs before sample QC. Result: over the 253 analysed samples, 71 of the 1,658 markers have MAF < 0.01, 13 of them monomorphic. Pre-QC, 134 markers fall on different sides of 0.01 depending on founders-only vs all samples (founders-only removes 1,679 at MAF < 0.01, all samples 1,611). Options: add `--nonfounders` in step 1, and/or re-apply `--maf` after sample QC; either changes the real marker set → real steps 1–8 rerun. Sim step 1 not checked for the same issue.

## 19. Real data with only MAF > 0.3 markers (set up 2026-12-04, not submitted)
- User: repeat the whole real analysis with only SNPs with MAF > 0.3. Count: **433 of 1,658** (MAF over the 253 final samples; founders-only 430; if applied before sample QC 445). Per chromosome 11–67 (chr1 67, chr16 11).
- Setup: own working folder `RealMAF03/` (link `Scripts -> ../Scripts`); every real script uses only `<workingDir>/Real_data/` and `<workingDir>/Scripts/`, so nothing in the main `Real_data/` is touched. Step 1 (`1_PreparingData_realData.R`) has an optional 4th argument `mafFinal`: after the unchanged marker + sample QC it writes `Slov_fM_QC_allMAF` (all markers), computes MAF with `--freq --nonfounders`, and keeps markers with MAF > mafFinal as `Slov_fM_QC` (all later steps read `Slov_fM_QC*`). Sequoia and Colony real now read `Data/SNP_samples_2022.csv` (written by step 1, same content) instead of the copy at the top of `Real_data/` (would not exist in a new folder).
- Tested locally (scratchpad, real raw data): without the 4th argument step 1 reproduces the current `Slov_fM_QC.bed/.bim/.fam` byte for byte; with 0.3 → 433 markers, the same 253 samples, exactly the expected marker list.
- Chained submit script `Scripts/sbatch/Real_pipeline_sbatch.sh <workingDir> <tag> [mafFinal]` (14 jobs, afterok): 1 → AlphaAssign, KING, Colony; AlphaAssign → Sequoia, Beagle; 3 → 3b ×3, 4 → 5 → 6, 7 → 8. Dry run with a stub sbatch OK. To run: `bash Real_pipeline_sbatch.sh /home/jo319kis/Projects/Honeybee_patriline_paper/RealMAF03 MAF03 0.3`.
- Caveats: real steps 3–8 have not been run as cluster jobs this way before, and real 4–8 not since May/June (also pending for the main data); with 11–67 markers per chromosome the haplotype steps (phasing, sister similarity) have much less information than with 1,658, while the parentage tools are usually fine with a few hundred high-MAF SNPs.

## 20. MAF real vs simulated (2026-12-04)
- `Outputs_MAF/MAF_real_vs_sim.png` + `MAF_real_vs_sim_summary.csv` (script `Plot_MAF_real_vs_sim.R`; PLINK `--freq --nonfounders` on the QC'd files, all 10 reps, SNP4 = 2k, SNP5 = 50k, NoGE + WithGE in `frq/`). User decided to run the real MAF > 0.3 analysis (section 19; submit command given, run by the user on the cluster).
- Real vs sim (NoGE, mean of reps): median MAF 0.16 vs 0.22 (2k and 50k alike); MAF < 0.05: 20% vs 12%; MAF > 0.3: 26% vs 36%; MAF > 0.4: 13% vs 18%; monomorphic: 13 vs 0. 2k and 50k spectra identical; WithGE ≈ NoGE. Between 0.05 and 0.25 real ≈ sim. Absolute count of MAF > 0.3 markers: real 433, sim 2k 436 → the real MAF>0.3 set has as many common SNPs as sim 2k.
- Sim spectrum zig-zags at low MAF (peak at 0.02–0.04): family structure — every allele comes from the 12 founders, and one copy in a queen reaches ~half of her ~30 workers (≈16/504 ≈ 0.03). Real has many more markers below 0.02 (7.3% vs 0.3%): rare alleles carried by single individuals (unsampled fathers/drones, genotyping errors).
- Sim QC uses `--maf 0.01` founders-only too (12 founders = 8 queens + 4 DPCs, 240 workers with parents), but in the sim all worker alleles come from the founders, so in effect it only removes markers monomorphic in all samples.

## 21. Main real data steps 4–8 rerun (2026-12-04, locally) + step-8 MS summary
- Run locally one after the other (real data is small; workspaces 1–2 MB), logs in `Real_data/Pipeline/logs/`, inputs = the 11-23 step 1–3 outputs (1,658 markers; Beagle 1,642 after noDupPos). All exit 0, no errors. Times: step 4 40 s, 5 4 min, 6 19 s, 7 4 s, 8 3 s.
- Step 4: every ID carries its own Beagle haplotypes (matPed 245/245, recPed 249/249, 0 NA) → bug B fixed for real too. Step 5: Route 1 118 workers (sires 3548 43, 3550 34, 3551 14, 3552 27 = the 11-23 AlphaAssign), Route 2 237 workers.
- Step 6 (opposing-allele rate, % of parent-homozygous markers): Route 1 maternal 1.84, paternal vs reconstructed sire 2.27 (median per worker 2.21; by sire: 3548 1.78, 3550 2.33, 3551 1.48, 3552 2.70); Route 2 maternal 0.45.
- Step 7/8 (PatSis, 8 queens): mean patrilines per queen by sister threshold 1.0/0.95/0.90/0.85/0.75 — Route 1 (15 workers/queen) 14.8/8.8/5.5/3.8/1.5; Route 2 (30 workers/queen) 29.4/10.8/9.9/6.5/2.8. Summary `Real_data/Outputs/PatrilineDetermination/Patriline_summary.csv`, plot `Patriline_determination_PaSis_real.png` (project root).
- Step-8 MS summary (`8_Summarise_MS_simData.R`) run locally → `MS_plot.png`, `Opposing_rate_summary.csv` (root). Plot changed: each panel's curves scaled so the mean curve peaks at 1 (peak heights differed ~100×; most panels looked flat), x breaks 0.1/0.15/0.2. Opposing % (NoGE; WithGE within 0.1): R1 recPed 2k 1.38 pat / 1.35 mat, 50k 0.01/0.01; R1 matPed 2k 0.69/0.28, 50k 0.21/0.11; R1 noPed 2k 0.77/0.62, 50k 1.60/1.58; R2 matPed mat 2k 0.27, 50k 0.11; True 0. Real R1 recPed 2.27/1.84, R2 0.45 — same ordering as sim 2k, about 1.5× higher. MAD is not comparable across data types (≈ 0.5 × share of markers where the parent is heterozygous: True ~0.12 on all segregating sites, sim arrays ~0.18, real ~0.15 with its lower MAF) → use the opposing rate.

## 22. All summaries rerun; Colony processing + step 9; MAF > 0.3 real results (2026-12-04 afternoon)
- Ran locally (logs `Outputs_logs_2026-12-04/`): `8_Summarise_Imputation_CV.R` (first run; `Outputs_ImputationCV/`, numbers = section 11), `2-2_Colony_process_output.R` for reps 1–10 (+ real), `9_Summarise_pedigreeReconstruction.R` (`PedigreeReconstruction_results.csv/.png`). Not rerun: `8_Summarise_Haplotype_Accuracy.R` (loads every rep's 100 MB step-5 workspace for the old raw-phasing check, NoGE recPed/matPed only; superseded by the 5b/step-8 phasing summary).
- Sim Colony SNP5 pairwise (PLS) runs done by the user 12-04 ~11:26–11:45 (all 10 reps, NoGE + WithGE, ~18 min each, 240 offspring). The PLS check job (rep 1 SNP4 vs the FL run's PairwisePaternity) was not run. FL no-inbreeding SNP5 jobs running.
- `2-2_Colony_process_output.R` fixes: `library(dplyr)` (real part used stats::filter; select() missing); real pedCompare selected `OffspringID` after the merge had renamed it `ID`; reads `Data/SNP_samples_2022.csv`. Sim Colony (mean of 10 reps, of 240 workers, assigned/correct): SNP1 NoGE 98/93, WithGE 11/11; SNP2 240/239; SNP3–5 240/240. Real: 140 of 237 workers with a sire (11-25 run).
- Step 9 (% assigned / % correct, sim mean): AlphaAssign SNP1 0, SNP2–5 100/~100; KING SNP1 65/29, SNP2 80/92, SNP3 93/100, SNP4 98/100, SNP5 96/100; Sequoia SNP1 7/89, SNP2 98.6/100, SNP3 99.5, SNP4 99.9, **SNP5 0** (Sequoia log: 35,303 SNPs → "assigned 20 dams and 0 sires"; at 1,242 SNPs 240 dams / 237 sires — Sequoia not usable on the dense 50k panel as is; decide: report, or run on a thinned subset); Colony SNP1 41 (WithGE 4.5), SNP2–5 100/~100. Real: AlphaAssign 49.0%, Colony 59.1%, Sequoia 24.1%, KING 23.7%. Sim AlphaAssign results are from 07-06, valid (sim data 05-06, script 06-02).
- **MAF > 0.3 real (`RealMAF03/`)**: cluster run (user) did steps 1–4, AlphaAssign, KING, Sequoia, 3b; step 5 stopped on a three-way tie ("Multiple if statements are true", worker 24, chr 15, scores 16/16/1.71/16). Fix in `Route1_flipping` (both copies): three scores tied at the maximum fire two rules that always give the same assignment (checked all four positions of the low score), so the check now lets them pass. Still stopping (methods decision, never happened yet): four-way ties ("All values are equal") and the 24 patterns where two scores tie at the max and the other two also tie (no rule fires). Steps 4–8 then run locally (the cluster step-4 workspace stores the cluster workingDir, so step 4 was redone locally first); Colony MAF03 still running on the cluster; the cluster's pending 6–8 jobs will never start (cancel them).
- MAF03 vs all 1,658 SNPs: AlphaAssign 88 vs 118 sires — **the 88 are identical, and the 30 lost are exactly the doubtful ones (27 → B0003552, 3 weak → B0003550)**; KING 57 vs 57; Sequoia 75 vs 57 sires (232 vs 196 dams). Opposing %: R1 maternal 2.69 vs 1.84, paternal 3.33 vs 2.27; R2 maternal 1.38 vs 0.45. Patrilines per queen at sister 1.0/0.95/0.90/0.85/0.75: R1 11.0/10.4/5.1/3.9/2.4 (vs 14.8/8.8/5.5/3.8/1.5; 11 workers per queen), R2 29.6/16.9/11.2/10.1/7.2 (vs 29.4/10.8/9.9/6.5/2.8).
- Decided 2026-12-04 (user): phasing accuracy is scored on the simulated data only (5b / step-8 phasing summary); no indirect phasing-accuracy measure on the real data, and no real noPed phasing.

## 23. Colony: pairwise vs full-likelihood paternity (recomputed 2026-12-04, all 10 reps)
- Script: scratchpad `colony_fl_vs_pw.R` (PW = `.PairwisePaternity`, FL = `.Paternity`; FL fathers named `*`/`#` = inferred unsampled → not assigned). SNP1–4 = November FL runs with inbreeding; SNP5 FL not available (PLS run's `.Paternity` is not FL; FL no-inbreeding runs still iterating at 13:26).
- % of 240 workers with a sire, NoGE / WithGE: SNP1 PW 41 / 4.5, FL 9 / 8 (ProbDad1 ≥ 0.95: 1 / 0); SNP2 PW 100, FL 55 / 54 (26 / 29); SNP3 PW 100, FL 89 / 88 (85 / 88); SNP4 PW 100, FL 89 / 88 (88 / 85; per rep 143–240). FL accuracy ≈ PW (SNP1 ~91%, SNP2 99.8%, SNP3–4 100%); where both assign, same sire (except ~1 worker per rep at SNP2).
- Real: PW 140/237 (B0003548 43, 3550 44, 3551 14, **3552 39**); FL 56 (all ProbDad1 ≥ 0.95; 3548 11, 3550 31, 3551 14, **3552 0**); all 56 = PW sire = AlphaAssign sire; all 118 AlphaAssign sires = PW sire. FL, Sequoia, KING and MAF>0.3 AlphaAssign all give B0003552 nothing.
- Effect on step 9 if FL were reported: Colony assignment rate SNP2 100→55, SNP3–4 100→89, real 59→24; accuracy unchanged. Decision still open (12-03 decision = PW).
- Why FL assigns fewer (checked 2026-12-04 on `.BestConfig`; `.Paternity` simply omits workers without a candidate sire): the workers FL gives to inferred unsampled fathers (`*`/`#`) are always **whole drone patrilines** (SNP3–4: 0 split patrilines), and the share rises with patriline size — SNP3–4: 1–2 workers ~0%, 3 workers 5–8%, 4–5 workers ~40%, > 5 workers 100%; SNP2 already 21–72% for 1–5 workers. Each inferred father collects ~2.6 true drone patrilines (~2.5 inferred fathers per DPC). Interpretation: Colony's diploid model lets a father pass a random allele to each offspring, so k daughters of one drone sharing the same paternal allele at a locus where the DPC is heterozygous costs (1/2)^(k−1) per locus; an inferred unsampled father homozygous there fits for free → large patrilines go to unsampled fathers. Pairwise scores each worker–DPC pair alone and never sees that cost. So FL's lower rate is model mismatch (drone fathers are haploid, the candidate is the diploid DPC), not lower accuracy.

## 24. Real-data inbreeding: GRM F and ROH (2026-12-04)
- GRM (VanRaden method 1, `Data/Slov_fM_QC`, 253 × 1,658, p from all samples, missing = mean): F = diag(G) − 1. Queens mean −0.053 (−0.121 to 0.010; B0003350 0.010, 3389 −0.027, 3436 −0.086, 3467 −0.085, 3509 −0.008, 3553 −0.046, 3583 −0.121, 3631 −0.064); DPCs −0.060; workers −0.058; mean diag(G) 0.942 (p from the related sample). PLINK `--het` F queens mean −0.078, none > 0. → no inbreeding.
- ROH (PLINK `--homozyg`, outputs `Real_data/Outputs/ROH/`): panel 7.8 SNPs/Mb (median gap 75 kb, max 1.6 Mb). Defaults: 0 ROH. Low-density settings (≥ 15 SNPs, ≥ 1 Mb, density 250 kb/SNP, gap 1 Mb, window 15 SNPs, 2 missing, threshold 0.05): window-het 1 → 3,923 ROH, median 2.2 Mb, F_ROH (/212.6 Mb) queens 0.178, workers 0.176, DPCs 0.259; window-het 0 → 1,054 ROH, queens 0.037, workers 0.039, DPCs 0.078. Null (positions shuffled within chromosome, 3 shuffles): het 1 queens 0.139, workers 0.157, DPCs 0.212; het 0 queens 0.025, workers 0.032, DPCs 0.048 → most "ROH" are chance runs; the small excess can come from LD. With ~22 cM/Mb, a 2 Mb run ≈ 44 cM ≈ an inbreeding loop of ~2 meioses, so this panel could only detect very close inbreeding. 16 duplicated SNP names remain in `Slov_fM_QC` (duplicate positions; removed later by the Beagle noDupPos step).
- Relatedness (2026-12-04; KING-robust via plink2 `--make-king-table` on the 8 queens + 4 DPQs, and the GRM above): DPQ–queen pairs unrelated — KING −0.065 to 0.028 for B0003548/3551/3552 (mean −0.025), GRM −0.16 to 0.06; none at first-cousin level (0.0625). **B0003550 is an outlier**: KING −0.16 to −0.23 with every queen, because it has the lowest heterozygosity of all 253 samples (0.210 vs mean 0.284, z −4.2, PLINK F 0.19) and the highest missingness among queens/DPQs (6.7%) — like B0003549 (removed, het 0.058) but milder, passed the 6-SD rule. Possibly partial allele dropout; it sires 31–44 workers (AlphaAssign 34, Colony PW 44, FL 31). Queens are related among themselves: 11 of 28 pairs > 0.0625; B0003583–B0003350 0.187, B0003631–B0003553 0.168, B0003631–B0003436 0.128. DPQs B0003551–B0003548 0.115. Honeybee expectations (haploid drones): daughters of one queen are 0.375 if they share the drone, 0.25 if their drones are brothers (same DPQ), 0.125 if the drones come from unrelated DPQs.
- **PLS check done 2026-12-04 13:50** (`2_Colony_simData_pairwise_check_sbatch.sh`, rep 1 NoGE SNP4, 1.4 min): `SimRep1/Data/Colony_PLS_check/NoGE_SNP4.PairwisePaternity` is **byte-identical** to `Data/Colony/NoGE_SNP4.PairwisePaternity` from the November FL run → SNP5 (PLS-only) and SNP1–4 (pairwise step of FL runs) are directly comparable.
- Status 16:40: still running on the cluster — 20 Colony SNP5 FL no-inbreeding jobs (started 11:26, logs updating, none finished; 200 h limit) and the RealMAF03 Colony (started ~12:03; main real Colony took 37 h). Pending forever: Real_MAF03_6/7/8 (dependency on the failed cluster step 5; done locally instead).

## 25. Weekend status (checked 2026-12-07 08:20)
- **RealMAF03 Colony ✅** 12-04 12:03 → 12-05 05:31 (1,049 min ≈ 17.5 h; main real run 37 h). Pairwise (PW, what the processing reads): 149 of 237 workers with a sire (B0003548 43, 3550 54, 3551 14, 3552 38) vs 140 with all 1,658 SNPs; all 137 workers assigned in both runs have the same sire (3 lost, 12 gained, mostly → 3550). Full likelihood (FL, `.BestConfig`): 57 (3548 11, 3550 31, 3551 14, **3552 1**) vs 56; the 56 are identical, +1 worker to B0003552. PW agrees with MAF03 AlphaAssign for all 88 of its sires. Colony processing / step 9 for MAF03 not run yet. Cluster jobs Real_MAF03_6/7/8 (pending forever) still to cancel if not done.
- **Sim Colony SNP5 FL no-inbreeding: 20 jobs still running, none finished** (no BestConfig). CPU time 2,870–4,070 min (48–68 h) of the 200 h limit (limit ≈ 12-12 ~19:30). NoGE at temperature round Tmr 8–10, WithGE only at Tmr 2–3 (much slower, as in July: NoGE 6.2 h vs WithGE 61 h). Finish time not predictable from the log.

## 26. Why Sequoia assigns no sires at 50k (2026-12-07, SimRep1 NoGE, local tests; scripts in `Notes/2026-12-07_sequoia_snp_number/`)
- Not only sires: the SNP5 runs assign only 20 (NoGE) / 23 (WithGE) of 240 **dams** too (2k: 240 dams, 237 sires). Sequoia 3.2.0, `Module = "par"`, defaults (Err 1e-4, Tassign 0.5, Tfilter −2); same in July.
- **Not the data:** `CalcPairLL` on 15 true worker–mother and 15 worker–DPC pairs: at 35,303 SNPs PO is the most likely relationship for all mothers (next best −500 log10) and 11/15 DPCs (vs 8/15 at 1,242 SNPs). Total likelihood finite (SNP5 −76.7 per SNP after assignment vs SNP4 −49.9) → no numerical failure; the assignment step just accepts almost nothing.
- **It is the SNP number:** the same 50k data thinned at random — 1,242 SNPs: 240 dams / 238 sires (all correct); **5,000: 240 / 240 (all correct)**; 10,000: 240 / 70; 20,000: 110 / 0; 35,303: 20 / 0. Every assignment that is made is correct; Sequoia only stops assigning.
- **Not the drone (supersister) structure:** at 20,000 SNPs, one worker per drone (119 workers; no supersisters, so the honeybee structure matches Sequoia's diploid model) → 62 dams / 0 sires; supersister pairs (118 workers) → 64 / 0. Same failure.
- Remaining explanation (not proven): Sequoia multiplies per-SNP likelihoods as if SNPs were independent; with 12 founders the 50k panel is in strong LD and allele frequencies come from a sample of 8 families, so small model misfits are counted 35,000 times. Sequoia's help (`?sequoia`, example 2): "ideally, select 400-700 SNPs: high MAF & low LD".
- Options: report SNP5 = not usable with Sequoia as is, or run Sequoia SNP5 on a thinned subset (5,000 random SNPs worked perfectly in rep 1; or 400–700 high-MAF low-LD SNPs per the author). Not decided.

## 27. Decisions 2026-12-07 (user)
- Colony full-likelihood numbers go in the **supplement** (main text = pairwise, as decided 12-03).
- Real `--maf` founders-only (section 18): **leave as is** (user, 2026-12-07). The raw lab file `newPat_12.ped` lists mothers for the 90 workers of B0003350/3389/3436 (no fathers), so the `--maf 0.01` frequencies came from 198 of 288 samples; effect small (71 of 1,658 final markers MAF < 0.01 over 253 samples, 13 monomorphic). Step-5 tie handling (four-way / two-pair ties): not needed — never occurred; the script stops if it does.
- **Reproducibility / seeds (checked 2026-12-07):** the simulation itself (step 0 `0_CreateFounders_simData.R`: `simulateHoneyBeeGenomes`, 10 generations of random crosses, SNP-chip sampling; step 1 `1_PreparingData_simData.R`: mating, arrays, WithGE errors via `rbinom`/`sample`) has **no `set.seed`** → rerunning gives different populations. The generated data are saved per rep (May 2026: `Pipeline/0_FounderPop_inbred.RData`, `Data/SP_object.Rdata`, `Data/Pop_withFathers.Rdata`, `Data/Sim_NoGE|WithGE/` PLINK files), so everything downstream is reproducible from those files. Downstream: Beagle 4.0 default seed (no `seed=` given → fixed), Colony seed 123, 3b seed 2026 (+ rep/GE/array offsets); step-5 Route 2 random tie-break (`sample`, no seed) never fired in any sim or real log → step 5 deterministic in practice. To do for the paper: archive the SimRep data (can't be regenerated exactly); optionally add `set.seed(Rep)` to steps 0–1 for future runs (changes nothing for existing reps).

## 28. Real paternity, all SNPs vs MAF > 0.3, all tools (2026-12-07)
- Per-worker table: `Real_data/Outputs/Paternity_all_vs_MAF03_perWorker.csv` (237 final workers with a known mother; columns tool × marker set). Colony pairwise = `.PairwisePaternity`, full likelihood = `.BestConfig` (DPC fathers only).
- Workers with a sire, all SNPs → MAF > 0.3: AlphaAssign 118 → 88; Colony PW 140 → 149; Colony FL 56 → 57; Sequoia 57 → 75; KING 57 → 57.
- **No conflicts anywhere:** no worker gets different sires from different tools or from the two marker sets; all differences are assigned vs not assigned.
- By DPC: B0003551 14 in every tool and set. B0003548 43 (AA, Colony PW, Sequoia MAF03, KING MAF03; Colony FL 11, Sequoia all-SNP 31). B0003550 varies most (AA 31–34, PW 44–54, FL 31, Sequoia 13–18, KING 2/0 — KING likely hit by B0003550's low heterozygosity, section 24). B0003552: only AA all-SNP (27) and Colony PW (39/38); 0 in AA MAF03, Sequoia, KING; FL 0/1.
- Support (number of 5 tools naming the sire): all SNPs ≥ 3 tools 86 workers, MAF03 88; B0003552 workers never have > 2.

## 29. Relatedness real vs sim: allele-frequency base, per-replicate plot (2026-12-10)
- Question (user): use p = 0.5 for both GRMs instead of each data set's own frequencies? **No.** With p = 0.5 the expected G for an unrelated, non-inbred pair is 2·mean((1−2p)²) over SNPs, which depends on the MAF spectrum: real (mean MAF 0.19) 0.93, sim 2K (0.23–0.24) 0.71–0.77; self (G−1) 0.47 vs 0.35–0.39. So p = 0.5 shifts real by ~0.2 more than sim, purely from the panel, larger than the differences of interest. Own frequencies (both samples = 8 queens × 30 workers + 4 DPQs/DPCs) are like for like for within-colony values; between-group values depend on sample composition (sim DPQs are sisters and father every worker → they pull the sample frequencies). Proposed frequency-free check: KING-robust kinship (not done yet).
- `0a_Compare_real_sim_data_relatedness.R` now also writes `Relatedness_between_groups_perRep.png/.csv` (off-diagonal only: queen-queen, DPQ-DPQ, queen-DPQ; real + each replicate). Means: queen-queen real −0.001, reps 0.048–0.125; DPQ-DPQ real 0.000, reps 0.066–0.150; queen-DPQ real −0.088, reps −0.18 to −0.26. Every replicate on the same side of the real value; rep 8 the most extreme in all three. Sim DPQs are sisters (0.66 vs founder frequencies) but only ~0.1 with own-sample frequencies → the centring effect.
- Founders (step 0, commit 8f32d88): `simulateHoneyBeeGenomes(nCar = 30, nChr = 16, nSegSites = 3200, Ne = 3000)` → 30 unrelated base queens (by definition: vs their own frequencies pairs ≈ −1/29, F ≈ 0); 9 rounds of bee mating in a closed 30-queen population (100 drones per queen, 1 daughter queen per colony) → gen-10 queens F 0.09, queen pairs 0.18. DPQs = 4 daughters of gen-10 queen 2 mated to drones of gen-10 queen 1; the 8 experimental queens = gen-10 queens 3–10 (step 1 `basePop[3:10]`). No base exists for the real data, so founder-based values are sim-only.
- **Part 2 now per generation (2026-12-10).** Step 0 saved genotypes only for generation 10 and the DPQs, but ran with `trackPed` + `trackRec` (pedigree of 27,379 bees in `SP`). `SP$ibdHaplo(iids)` + the founder haplotypes rebuild every queen exactly (checked in all 10 reps: rebuilt gen-10 queens and DPQs == saved genotypes, 0 mismatches). Queens per generation from the pedigree: gen 1 = founders; 2–9 = daughters of the previous generation's queens that produced drones (step 0 made 30–35 virgin queens per generation, the extras have no offspring); 10 = saved `basePop`. Outputs `Relatedness_by_generation.png/_summary.csv` (old `Relatedness_founders_vs_gen10.*` removed). Mean over reps, gen 1 → 5 → 10: queen pairs 2K −0.03 → 0.07 → 0.18 (all sites same); inbreeding 2K −0.02 → 0.07 → 0.18 vs all sites −0.02 → 0.03 → 0.09; DPQ–DPQ 0.70 (all 0.66), queen–DPQ 0.17.
- **2K inbreeding is inflated by ascertainment:** rep 1 gen 10, true IBD (founder haplotypes) F 0.134 / queen pairs 0.223; VanRaden all sites 0.121 / 0.193; VanRaden 2K QC 0.195 / 0.178. The 2K QC set keeps only SNPs polymorphic in the study sample (0 of them monomorphic in the 30 gen-10 queens vs 23% of all sites; founder MAF 0.25 vs 0.20) → F overestimated, relationships fine. True IBD (`calcBeeGRMIbd`) is available as an exact alternative.
- `Relatedness_by_generation.png` (12-10, user): real data added as a separate right-hand block, next to the simulated study bees computed the same way (Part 1: own-sample allele frequencies; real 1,658 SNPs, sim WithGE 2K). Left block (founder base) and right block (own-sample base) are not comparable with each other; stated in the caption.
- **Why sim DPQs' own-sample inbreeding is −0.38 (12-10, rep 1 check):** every worker's paternal haplotype is a DPQ gamete → 49% of the study sample's haplotypes come from 4 sister DPQs, so p is pulled to their genotypes and they look "average" (diagonal < 1); the queens are pushed up by the same pull. Rep 1 DPQ / queen inbreeding with p from: all bees −0.45 / 0.15; workers only −0.46 / 0.16; queens + DPQs −0.32 / 0.00; queens only 0.07 / −0.10. Real DPCs are not pulled (4 unrelated, sire ~half of the workers).
- **Right block now centred on the whole genotyped population (user, 12-10):** sim = all generation-10 bees (30 queens incl. the 22 not in the study with true genotypes, 4 DPQs, 240 workers; 274 bees), real = all 283 bees passing sample QC (`Slov_fM_QC_allInd`: the 253 + 30 workers of B0003710). Own `vanraden_p()` (Gmatrix cannot take external p; with missing data Gmatrix mean-imputes and counts imputed bees only in the frequency denominator, ≤ 0.02 off). Means sim / real: queens' F 0.13 / −0.06, DPQs/DPCs' F −0.37 / −0.07, queen–queen 0.05 / 0.00, DPQ–DPQ 0.11 / −0.01, queen–DPQ −0.20 / −0.09 (`Relatedness_study_bees_popBase_summary.csv`). Almost unchanged from the study-sample base: the 240 workers still carry the DPQ gametes (~45% of the 274 bees' haplotypes).

## 30. Step 9 rerun with Colony pairwise timing (2026-12-10)
- The SNP1–4 pairwise timing jobs (`2_Colony_simData_pairwise_timing_sbatch_loop.sh`, 12-09 14:52 → 15:00–15:03) finished in all 10 reps: 8 rows in each `Timing_pairwise.csv`, `.err` has only package messages. All 80 `Data/Colony_PLS/*_SNP1-4.PairwisePaternity` files are **byte-identical** to the reported `Data/Colony` ones.
- Step 9 was rerun locally (6 s, 0.2 GB). `PedigreeReconstruction_results.csv/.png` are **byte-identical to 12-04**, because no input changed. Backup of the 12-04 files: scratchpad `step9_old_2026-12-04/`. The only warning is "Removed 4 rows" (accuracy NA where nothing was assigned: AlphaAssign 16 SNPs, Sequoia 50K).
- New timing tables: `PedigreeReconstruction_timing_perRep.csv`, `_summary.csv`, `_real.csv`. Mean minutes per run, NoGE / WithGE:
  - AlphaAssign: 0.06–0.12; NoGE 16 SNPs is 0.68.
  - KING: < 0.01.
  - Sequoia: 0.04–0.27 for 16 SNPs to 2K; 11.5 for 50K.
  - Colony pairwise: 0.8–1.5 for 16 SNPs to 2K; 18.3 / 12.0 for 50K.
  - Real data: AlphaAssign 0.07, KING 0.01, Sequoia 0.18; Colony 2,215 (the full-likelihood run; no pairwise-only real run yet).
- **Why real Sequoia went from 0 sires (June, `Real_data/Outputs/Sequoia/SequoiaOld/`) to 57 (checked 2026-12-10).**
  - The June run coded all 284 individuals Sex = 1 (female), including the 5 DPCs. The old script took the DPCs from `unique(pedigree_file$sire)`, but the sire column of `Real_Data_pedigree.csv` is all 0, so the DPCs ended up among the workers.
  - Sequoia only assigns Sex 2 (male) or 3 (unknown) as sires, so no sire was possible.
  - Fixed under item 15 (2026-11-20): DPCs coded Sex = 2, Module "par".
  - With those settings, the pre-QC-change files gave 48 sires; the current files give 57. All agree with AlphaAssign.
- **Real Colony in pairwise mode (2026-12-10).**
  - Why it wasn't done before: the real FL run finished (37 h), and its `.PairwisePaternity`, written in the first minutes, is the reported result. A PLS-only run was only needed for sim SNP5 (FL never finished) and for timing.
  - `2-2_Colony_realData.R` now takes a 3rd argument `FL` (default) or `PLS`. `PLS` writes `Data/Colony_PLS` and `Outputs/Colony/Timing_pairwise.csv`.
  - Checks: the FL `.dat` is byte-identical to the old script's output and to the `.dat` of the 11-24 cluster run. The PLS `.dat` differs only in the analysis-method line.
  - Local PLS run (scratchpad copy, real binary): 0.98 min, 0.23 GB.
  - Comparison with the FL run's files:
    - `PairwisePaternity` (the reported file; 140 workers with a sire), `PairwiseMaternity` and `PairCluster`: **byte-identical**.
    - `PairwiseFullSibDyad` (FL 1,911 pairs vs PLS 2,418) and `PairwiseHalfSibDyad` (4,615 vs 4,083): differ. Neither is used by any script.
    - In the sim rep-1 SNP4 check all four pairwise files were identical, so it is unclear why the real sib dyads differ.
  - Machine speed: sim rep 1 NoGE SNP4 PLS took 0.7 min locally vs 1.35 min on the cluster, so the real time for the table should come from the cluster (`Scripts/sbatch/2_Colony_realData_pairwise_sbatch.sh`, 1 CPU).
  - Step 9 now reads the real Colony time from `Timing_pairwise.csv`, falling back to the FL time with a warning; both cases were tested on copies.
- **Real Colony pairwise on the cluster (2026-12-10 12:06–12:08, `2_Colony_realData_pairwise_sbatch.sh`, 1 CPU): 2.20 min.**
  - `Real_data/Data/Colony_PLS/Real_data.PairwisePaternity` is byte-identical to the reported FL-run file.
  - Step 9 rerun at 12:14: the real Colony time now comes from the pairwise run (no fallback warning). The results CSV is unchanged.
  - Run-time table for the paper (minutes; simulated data mean ± SD over 10 reps):
    - Colony pairwise: 0.8–1.5 at 16–2K SNPs, 18.3 / 12.0 at 50K.
    - Sequoia: 0.04–0.27; 11.5 at 50K.
    - KING: < 0.01.
    - AlphaAssign: 0.06–0.12; NoGE 16 SNPs 0.68.
    - Real data: Colony 2.2, Sequoia 0.18, KING 0.01, AlphaAssign 0.07.

## 31. Why the pedigree makes imputation worse (2026-12-10; closes the open item in section 11)

Source read: Beagle 4.0 r1399 (`beagle.r1399.src.zip`, same family code as the cluster's `beagle.4.0.jar`, built 2015-03-03): `main/NuclearFamilies.java`, `main/HapPairSampler.java`, `haplotype/Weights.java`.

- **What Beagle 4.0 does with `ped=`:**
  - Every genotyped offspring with genotyped parent(s) becomes its own duo or trio. A queen with N daughters is the parent in N separate duos. Each duo/trio is sampled on its own, so nothing models a parent jointly with all her offspring.
  - A parent's genotype probabilities are summed over her duos/trios (`gv.add(parent, …)` once per family). Each term is informed by one offspring, so this averages one-offspring posteriors instead of combining the offspring's evidence.
  - In the haplotype model (DAG) used to impute everyone, a haplotype inherited from a parent in the sample gets weight 0.01 instead of 1 (`Weights.get`). With matPed that is the worker's maternal haplotype; with recPed it is both worker haplotypes. This is meant to stop double-counting a child's copy of a parental haplotype in human trios.
- **Why that hurts in honeybees:**
  - At 2K (about 3 cM between markers on the real map) there is almost no population LD. A masked genotype is imputed mainly from relatives carrying the same segment: the queen's daughters, for the queen, and super-sisters, who all carry the same drone haplotype.
  - With noPed these copies count in full (2K NoGE: queens 99.3%, workers 94.0%). The pedigree down-weights exactly these copies.
  - recPed lists the DPC queen as father. Beagle then treats each worker's paternal haplotype as an independent gamete from that queen, so the shared drone haplotype of super-sisters is not used.
- **The data fit this** (`ImputationCV_byRole.csv`, sim 2K NoGE, noPed → matPed → recPed):
  - Queens (always parents): 99.3 → 81.3 → 82.0.
  - DPQs drop only when listed as parents: 98.6 → 99.0 → 90.7.
  - Workers: 94.0 → 90.6 (maternal copy down-weighted) → 79.9 (both copies).
  - Real data, same pattern: queens 94.8 → 87.0 → 83.7; workers 94.2 → 91.2 → 85.1.
  - Hom-minor calls are hit hardest (2K: 87.9 → 77.1 → 50.0): with less information from relatives, the call falls back towards the common allele.
  - At 50K a sample's own flanking markers carry the information, so the loss is small (workers 99.7 → 99.3 → 99.1).
- **Phasing vs imputation:** at observed heterozygous sites the duo/trio constraint fixes phase (Mendelian logic). This is why recPed phases best at 50K (section 16) while imputing worst.
- **Caveat:** the CV masks 10% of calls per run, including the parents' calls. The real input has 0.65% missing, so in the actual pipeline the penalty applies to far fewer cells and is probably smaller per cell.
- **Why the pedigree makes phasing worse at 2K but better at 50K** (added 2026-12-10; `PhasingAccuracy_perRep.csv`, NoGE, mean of 10 reps):

  | Array | Ped | het sites / worker | SER % | switches / worker | single-site flips | long switches / worker | PoO % |
  |---|---|---|---|---|---|---|---|
  | 2K | noPed | 423 | 2.58 | 10.9 | 61% | 4.6 | 96.4 |
  | 2K | matPed | 423 | 2.76 | 11.7 | 65% | 4.3 | 96.8 |
  | 2K | recPed | 423 | 6.12 | 25.9 | 73% | 7.9 | 91.4 |
  | 50K | noPed | 12,300 | 0.150 | 18.5 | 57% | 9.0 | 93.9 |
  | 50K | matPed | 12,300 | 0.091 | 11.2 | 50% | 5.8 | 99.2 |
  | 50K | recPed | 12,300 | 0.017 | 2.1 | 64% | 0.8 | 99.9 |

  - SER is per pair of neighbouring het sites, and 50K has 29× more het sites. Switches per worker are the comparable number. This also explains why noPed has a lower PoO at 50K than at 2K: 9.0 vs 4.6 long switches per worker.
  - Pedigree benefit: wherever a parent is homozygous, Mendelian logic fixes the worker's phase. At 50K these fixed sites are close together, so the sites in between (both parents het) are phased from the nearby fixed sites plus LD, and long switches almost vanish with recPed.
  - Pedigree cost: the worker haplotypes are down-weighted (see above), and the trio model treats each worker's paternal haplotype as a separate gamete from the DPQ. So the super-sisters' identical drone haplotype is no longer used. At 2K, where there is no LD and the fixed sites are several cM apart, that was what phased the sites where both parents are het. recPed's extra switches are mostly isolated single-site flips (73%).
  - matPed keeps the paternal haplotypes at full weight, so at 2K it stays close to noPed.
  - Ruled out: wrong sires. AlphaAssign assigns 100% correctly at 2K in the sim. The recPed "father" is the DPQ (4 per rep, 50–65 workers each; 8 queens × 30 workers).
  - Not tested directly: the error rate split by parental genotype class (would need the sim truth loaded).
- **Why noPed parent-of-origin accuracy is lower at 50K (93.9%) than at 2K (96.4%)** (added 2026-12-10):
  - Route 1 assigns maternal/paternal per chromosome, so PoO is lost through long switches. The loss per long switch is similar at both densities: 2K 3.6 points / 4.6 switches, 50K 6.1 points / 9.0 switches, about 0.7–0.8 points per long switch per worker.
  - Without a pedigree, 50K has about 2× more long switches per worker. The switch rate per het pair is 17× lower, but there are 29× more het pairs. Sim map, rep 1: 2K 1,242 markers at 4.05 cM spacing; 50K 35,303 markers at 0.145 cM; about 4,970–5,110 cM in total. A worker's het sites are ~12 cM apart at 2K and ~0.4 cM apart at 50K.
  - **Beagle 4.0 r1399 (the cluster jar, version checked) ignores `map=`.** `Main` reads the map, but `MainHelper`'s constructor drops it, and nothing else uses `GeneticMap`. `map=` is also missing from the help text and from the 4.0 manual. So the HMM works per marker interval, not per cM, and every interval is a chance to switch, however short.
  - Not tested: why the per-pair rate doesn't fall further. Possibly at 50K the model leans on local LD more than on the chromosome-long sharing between sisters. A check would be noPed phasing with Beagle 5 (`beagle.27Feb25.75f.jar` in `~/bin`, which uses the map; no `ped=` support).
  - Methods text: don't claim the genetic map informed phasing in Beagle 4.0.
- **What PoO_pct measures; the assignment step alone** (added 2026-12-10; from the per-chromosome `phase_acc` in `SimRep*/Pipeline/5b_Phasing_Accuracy.RData`, workers, NoGE, 10 reps × 240 workers × 16 chr = 38,400 chromosomes per condition):
  - PoO_pct is end-to-end: the share of a worker's heterozygous sites (truly het, called correctly) at which the haplotype labelled maternal carries the true maternal allele, pooled over workers and chromosomes. It mixes phasing and assignment.
  - Assignment alone: on chromosomes without a long switch it picked the right orientation in 100% of cases (Route 2 at 2K: 99.987–99.997%). Over all chromosomes it picked the orientation that is right for most of their sites in 98.1% (2K recPed) to 99.98% (50K recPed). The misses are all on chromosomes with long switches.
  - PoO_pct is within 0.0–0.25 points of the best labelling possible from the given phasing. So the differences in PoO_pct are differences in phasing (long switches).
- **Haplotype concordance = `phase_major_pct`** (added 2026-12-10): per worker × chromosome, her two Beagle haplotypes are paired with her two true haplotypes in the better-matching way, and the share of het sites (truly het, called correctly) with the same allele is counted. It needs no step-5 labels: the phased- and flipped-stage values are identical in all 120 rep × condition rows. NoGE, noPed / matPed / recPed: 2K 96.50 / 96.86 / 91.68; 50K 94.01 / 99.21 / 99.92. Suggested for the phasing table instead of PoO, with the assignment reported in one sentence.

## 32. Real data switched to phasing without a pedigree (2026-12-10; user decision, reverses the 12-04 "no real noPed phasing")

- **Why:** section 31. In the sim, Beagle 4.0's pedigree mode lowers imputation everywhere. At 2K-like density (the real chip: 1,642 markers, ~3 cM apart) it phases no better (maternal pedigree) or clearly worse (reconstructed pedigree). The pedigree is still used in step 5 to assign the haplotypes to the parents.
- **Script changes** (backups of the old versions in the session scratchpad only):
  - `3_RunBeagle_realData.R`: one Beagle run without `ped=` → `Outputs/Beagle_phasing/Slov_PHASED_noPedigree_chr*`, replacing the matPed and recPed runs. The PLINK conversion only touches these files. The ped files are still written but not used. The old pedigree phasings stay in the folder, unread. The `map=` comment was corrected (r1399 ignores the map).
  - `4_Converting_PhasedVCF_realData.R`: reads `noPedigree` and builds both `Slov_PhasedHaplotypes_matPed` (Route 2 individuals) and `_recPed` (Route 1 individuals) from it. The names are kept, so steps 5–8 run unchanged.
  - `8_Summarise_MS_simData.R`: real rows labelled `Pedigree = "noPed"` (were recPed / matPed). New plot row `Route2_noPed` (real only; sim Route 2 noPed is not run in step 6). Plot height 1000 → 1200. Tested on a copy: sim rows of `Opposing_rate_summary.csv` unchanged.
  - New `Scripts/sbatch/Real_rerun_from_step3_sbatch.sh <workingDir> <tag> [ms]`: chains 3 → 4 → 5 → 6 & 7 → 8 (+ MS summary after 6 with `ms`). Dry run with a stub sbatch: OK.
  - New link `RealMAF03/Scripts -> ../Scripts` (needed since the rename; the sbatch scripts check for it).
- **Local test on scratchpad copies** (Beagle jar from `~/bin`; no tabix locally, which only skips the `.tbi` index):
  - Main real: steps 3–8 exit 0. Step 3 4.3 min, step 5 4.4 min, the others < 30 s. Beagle logs: 253 singles, 0 duos/trios on every chromosome.
  - Step 4: same 245 / 249 individuals × 1,642 markers as before. Phased genotypes = each individual's own input calls at 100% of observed calls.
  - Main real, old → new: opposing % R1 maternal 1.84 → 0.98, R1 paternal (vs DPQ) 2.27 → 3.74, R2 maternal 0.45 → 1.29. Patrilines per queen at sister threshold 0.75/0.85/0.90/0.95/1.0: R1 1.5/3.8/5.5/8.8/14.8 → 2.4/3.5/5.4/5.5/14.8; R2 2.8/6.5/9.9/10.8/29.4 → 3.0/6.5/9.9/10.2/29.6.
  - **MAF03 (429 markers, ~11.5 cM apart, sparser than any sim array):** steps 3–8 exit 0, no step-5 tie stop. Opposing % R1 maternal 2.69 → 5.57, R1 paternal 3.33 → 6.76, R2 maternal 1.38 → 5.67. Patrilines at 0.95: R1 10.4 → 6.9, R2 16.9 → 21.6.
  - Caveat: with pedigree phasing, low opposing rates are partly by construction (Beagle made the haplotypes consistent with the listed parents), so the old and new opposing rates are not a like-for-like accuracy comparison. In the sim (2K) the noPed opposing rate was lower than recPed's (0.77/0.62 vs 1.38/1.35), matching the true accuracy.
- **To run on the cluster** (from `Scripts/sbatch`): `bash Real_rerun_from_step3_sbatch.sh /home/jo319kis/Projects/Honeybee_patriline_paper Main ms` and `bash Real_rerun_from_step3_sbatch.sh /home/jo319kis/Projects/Honeybee_patriline_paper/RealMAF03 MAF03`. 3b and step 9 do not need rerunning.
- **Backup of the pedigree-phasing real results** (before the rerun overwrites them): `Real_data/Backup_pedigreePhasing_2026-12-10/` and `RealMAF03/Real_data/Backup_pedigreePhasing_2026-12-10/`. They hold the step 3–8 workspaces, `Outputs/MendelianSampling`, `Outputs/PatrilineDetermination` and the real patriline plot; the main backup also holds `MS_plot.png` and `Opposing_rate_summary.csv`.

## 33. Real noPed rerun done; MS with recPed vs noPed phasing (2026-12-11)
- Cluster rerun (user, 12-11 ~10:15–10:23): `Real_Main_*` and `Real_MAF03_*` steps 3–8 + MS summary finished; `MS_plot.png` and `Opposing_rate_summary.csv` in the project root now carry the real noPed rows (sim rows unchanged).
- Sim comparison of Route 1 by phasing (all from the 12-04 runs, 10 reps): 2K — PoO recPed 91.2–91.4 / matPed 96.7–96.8 / noPed 96.4 %; opposing maternal 1.35–1.40 / 0.28–0.29 / 0.62 %; PatSis patrilines at sister 0.95 = 145–151 / 100 / 100 % of true; PatFatSis (father 0.95) correct father 93–95 / 100 / 100 %. 50K — PoO 99.9 / 99.2 / 93.9–94.3 %, opposing 0.01 / 0.11–0.23 / 1.5–1.6 %. → At the real chip's density, matPed ≈ noPed ≫ recPed for Route 1.
- New plot `Outputs_RealPhasingComparison/MS_real_by_phasing.png` (real MS, backup vs rerun; script kept only in the session scratchpad). Mean MAD: Route 1 maternal 0.157 (recPed) → 0.150 (noPed), Route 1 DPQ 0.169 → 0.166, Route 2 maternal 0.146 (matPed) → 0.153 (noPed). Opposing: R1 maternal 1.84 → 0.98 %, R1 DPQ 2.27 → 3.74 %, R2 maternal 0.45 → 1.29 %.
- **The higher R1 DPQ-side values with noPed come entirely from the 27 workers AlphaAssign assigned to B0003552**: DPQ-side MAD 0.191 → 0.205 and opposing 2.86 → 9.72 %, and all 27 have MAD > 0.19 (no other worker except 3 of B0003550). For the other DPCs noPed is equal or better: B0003548 (43 workers) opposing 1.85 → 1.34 %, B0003550 (34) 2.72 → 2.89 %, B0003551 (14) 1.39 → 1.25 %. With recPed phasing Beagle fitted the haplotypes to B0003552 as the father, hiding the mismatch. Consistent with the earlier doubts about B0003552 (Sequoia assigns no worker to it; Colony FL only 1) → the noPed phasing exposes likely wrong sire assignments that pedigree phasing masks.
- **Colony pairwise vs AlphaAssign (user question, 12-11).** Colony PW (140 workers) gives the same sire as AlphaAssign for all 118 AlphaAssign workers (incl. all 27 → B0003552) and adds 22: 10 → B0003550, 12 → B0003552. Genotype check without phasing (opposing homozygotes worker vs DPC, `Slov_fM_QC.raw`, 1,658 SNPs; script `real_sires_per_worker` in the session scratchpad only): fitting sires 0.1–0.3 % (B0003548 median 0.13 %, max 0.32; B0003551 0.12 / 0.18; most B0003550 0.19), unrelated DPCs 3.4–5 %. The 27 AlphaAssign → B0003552 workers: 1.6–3.1 % (median 2.25 %); the 22 Colony-only: 2.3–3.2 %; 3 of AlphaAssign's B0003550 workers 2.9–3.1 %. So these 30 (+22) fit no genotyped DPC: B0003552 is the least-bad candidate (probably related to their real sire's DPC), not the sire. Clear fits: 88 workers (43 B0003548, 31 B0003550, 14 B0003551, 0 B0003552); 153 of 241 have no genotyped DPC within 1 % (sire's DPC not genotyped, e.g. B0003549 removed by sample QC, or unsampled). Colony PW accepts them because the real (and sim) `.dat` sets allelic dropout and false-allele rates to 0.1 per locus (median 38 excluded loci for its B0003552 assignments vs 2–4 for fitting sires). Colony FL (sibship, unsampled fathers) and Sequoia do not assign them. The 30 = the "30 doubtful" AlphaAssign sires kept on 2026-11-23 (item 3b).
- **Colony full likelihood vs the others (user question, 12-11).** Against the genotype check (88 of 241 workers clearly fit a genotyped DPC): AlphaAssign 118 assigned = 88 fitting + 30 fitting no genotyped DPC; Colony PW 140 = 88 + 52; Colony FL 56 = 56 fitting + 0 (misses 32 clear B0003548 workers); Sequoia 57 = 57 + 0 (misses 31). No method ever gives a clearly fitting worker a different DPC. FL (`Real_data.Paternity`, all ProbDad1 = 1; `BestConfig` 25 fathers, 22 unsampled) puts all 27 AlphaAssign → B0003552 workers under unsampled fathers, 21 of them under one father `*7` (25 workers across 5 queens, like an ungenotyped DPC); `*10` (39 workers, 4 queens, incl. the 3 doubtful AlphaAssign → B0003550) is another. The 32 B0003548 workers FL misses sit in single-queen unsampled fathers (e.g. `*20` 10, `*8` 9), i.e. FL splits some DPC families rather than mis-assigning.

## 34. Sim Route 2 on the noPed phasing through steps 6–8 (2026-12-11; user: "rerun whatever we need with noPedigree")
- Real data is phased without a pedigree for both routes since the 12-11 rerun; sim Route 1 already had recPed/matPed/noPed in steps 6–8 (12-04). Missing: sim Route 2 noPed (step 5 and 5b had it; steps 6–8 did not).
- **Step 6** (`6_Checking_Gametic_MendelianSampling_Values_simData.R`): after the main Route 2 rows, a loop adds Route 2 on the noPed phasing from `Pipeline/5_Haplotype_ParentAssignments_noPed.RData` (`Route2_<GE>_SNP<arr>_noPed$phased_results_flipped`, `<GE>_SNP<arr>_PhasedHaplotypes_noPed`, `Worker_pedigree`), rows `Pedigree = "noPed"`; main Route 2 plot restricted to True + matPed; new `Outputs/MendelianSampling/Route2_noPed.png`. Tested on rep 1 NoGE 2k with the noPed file only: 240 workers in 3 s, maternal MS 0.1785, opposing 0.64 % (Route 1 noPed same rep: 0.1786 / 0.65 %; Route 2 matPed: 0.1764 / 0.32 %); columns match the existing Route 2 rows.
- **Step 7**: `PatSis_Route2` / `PatFatSis_Route2` take an optional 6th argument `matPed` (default, main step 5, output names unchanged) | `noPed` (outputs `Pipeline/7_<PatType>_<GE>_SNP<arr>_Route2_noPed.Rdata`), via new `route2_step5_input()` in `7_DeterminingPatrilines_functions.R` (loads the noPed file into its own environment); argument checked only for phased data (SimTrue ignores it). Route 2 wrappers pass `_PHASING_` (also in the job name). `7_DeterminingPatrilines_simData_loop.sh`: Route 2 runs matPed + noPed (440 jobs in total); SimTrue gets recPed for Route 1, matPed for Route 2. New `7_DeterminingPatrilines_simData_Route2noPed_loop.sh`: only the 80 new jobs. Dry runs with a stub `sbatch`: 80 / 440 jobs, correct phasing per script.
- **Step 8**: `8_Summarise_patrilines_simData.R` expects 44 step-7 results per rep (+ Route 2 noPed; each route's main phasing keeps the old name), plot column "R2 noPed", PNG width 2800 → 3300. `8_Summarise_MS_simData.R` needs no change (groups by `Pedigree`; `Route2_noPed` row existed for the real data). New wrapper `8_Summarise_MS_simData_sbatch.sh`.
- **Run order** (from `Scripts/sbatch`): `bash 6_Checking_Gametic_MS_simData_sbatch_loop.sh` and `bash 7_DeterminingPatrilines_simData_Route2noPed_loop.sh` (independent, can run together) → when all done: `sbatch 8_Summarise_PatrilineOutput_simData_sbatch.sh` and `sbatch 8_Summarise_MS_simData_sbatch.sh`.
- **Step 7 Route 2 noPed done (user, 12-11 ~11:25–11:27):** all 80 jobs "Done", all 80 `7_*_Route2_noPed.Rdata` present, every log says "Phasing pedigree: noPed", results differ from matPed. Patriline summary (`8_Summarise_patrilines_simData.R`) run locally 12-11 11:44 from the project folder: exit 0, 10 reps in every row, new R2 noPed columns in both plots (only ggplot "removed rows" warnings: Patriline/DPQ is NA for Route 2). Route 2 matPed → noPed: 2K identical (PatSis 100 % at sister 0.9/0.95, PatFatSis 100 % correct father); 50K PatSis 100 → 102–103 % at 0.95, PatFatSis correct father 100 → 98–99 %. R2 noPed ≈ R1 noPed throughout. Step 6 (10 jobs) was still running at 11:41 → then `sbatch 8_Summarise_MS_simData_sbatch.sh`.
- **Step 6 done (cluster, 12-11 ~12:00, all 10 reps, no errors):** `Route2_Mend_Sim.Rdata` now has matPed / noPed / True (960 / 960 / 240 rows per rep); `Route2_noPed.png` written. MS summary run locally 12-11 12:33 → `MS_plot.png`, `Opposing_rate_summary.csv` with the sim Route 2 noPed rows.
- **MAD minus its expected value (user, 12-11):** `8_Summarise_MS_simData.R` now also writes `MS_excess_plot.png` (same panels as `MS_plot.png`) and `MS_excess_summary.csv`. Per worker and side: expected = 0.5 × (1 − n_hom / n_markers) of her own parent (mother, or DPQ for Route 1 paternal) in the same run; excess = MAD − expected, which equals the share of loci with an opposing allele (checked: max difference 4e-17), so ≥ 0 and 0 when correct. Densities on one grid with one bandwidth (0.1 percentage points), reflected at 0; panels scaled to peak 1. Means (% of loci), sim WithGE 2K: Route 1 recPed 0.91 maternal / 0.93 paternal, matPed 0.19 / 0.47, noPed 0.40 / 0.50; Route 2 matPed 0.19, noPed 0.40; True 0. Real (noPed): Route 1 0.70 / 2.70 (largest worker 8.9 %; the B0003552 workers form a separate cluster at ~6–9 %), Route 2 0.92. A first version had a bug in `max_worker_excess_pct` (max taken after the mean replaced `excess`), fixed before the final run.
- **Correction (12-11):** the excess (MAD − expected) is opposing loci / all loci = opposing rate × (1 − H), so it has no ½H baseline but still scales with the parent's share of homozygous loci; only the opposing-allele rate (opposing / parent-homozygous loci) is independent of H. Script comment corrected. Discussed with the user: haplotype-level absolute MS reduces to ½H + share of opposing loci, i.e. the information is that of the opposing-allele rate (Mendelian inconsistencies).
- **Colony PLS vs FL, for the paper (12-11):** all 80 `SimRep*/Data/Colony_PLS/<GE>_SNP1–4.PairwisePaternity` (PLS-mode timing runs, 12-09) are byte-identical to the pairwise step of the FL runs (`Data/Colony/`). Mean run times (10 reps), PLS vs FL: SNP1 1.4–1.5 vs 27–28 min (~19×), SNP2 0.8 vs 477–490 min (~600×), SNP3 0.9 vs 730–877 min (790–1,000×), SNP4 1.3–1.4 vs 1,609–1,767 min (1,150–1,350×); SNP5 PLS 12–18 min, FL not finished after > 160 h; real 2.2 vs 2,215 min (~1,000×). FL assigns fewer workers than PW in the sim too (SNP2 130–133 vs 240, SNP3–4 211–214 vs 240, all FL assignments correct) and in the real data (56 vs 140).
- **PLS method vs FL vs pairwise paternity (user: compare PLS with FL, 12-11).** The PLS method's own result (`.Paternity` of the PLS-mode runs: `SimRep*/Data/Colony_PLS/` SNP1–4, `Data/Colony/` SNP5, `Real_data/Data/Colony_PLS/`) is NOT the `.PairwisePaternity` the pipeline reports. Sim, mean of 10 reps, workers assigned to a sampled DPQ / correct / wrong (of 240): SNP1 NoGE PLS 136/72/64, FL 22/20/2, PW 98/93/5; SNP2 PLS 128/82/46, FL 130–133/129–133/≤1, PW 240/239/1; SNP3 PLS 67–70/35–36/32–34, FL 211–214/all/0, PW 240/240/0; SNP4 PLS 63/33–34/29–30, FL 211–214/all/0, PW 240/240/0; SNP5 PLS 60–63/30–31/30–32, FL not finished, PW 240/240/0. PLS-method assignments are wrong about half the time even at ProbDad1 ≥ 0.95 (likely because the 4 sim DPQs are sisters). Real (genotype check): PLS 113 = 81 fitting + 32 → B0003552 (no genotyped DPC fits), FL 56 = 56 fitting, PW 140 = 88 fitting + 52 not. → "Colony" in the paper = the pairwise paternity analysis, not the PLS method.

## 35. Colony: report the full-likelihood paternity (2026-12-11; user decision, replaces the 12-03 pairwise decision)
- `2-2_Colony_process_output.R` rewritten: reads `<prefix>.Paternity` + `.BestConfig` of FL runs only (analysis method read from the `.dat` in the same folder; PLS runs skipped, so sim SNP5 has no Colony result: its FL runs never finished). Assigned = InferredDad1 is a sampled candidate (not `*n`/`#n`); no probability threshold, `_p95` counts written alongside; nOffspring = offspring in BestConfig. Sim part skipped when `<workingDir>/SimRep<Rep>` does not exist (so it also processes `RealMAF03`). The obsolete `Data/Colony_inbreeding` real variant is no longer processed (its FL results date from July, older than its input). Old pairwise version in the session scratchpad only.
- `2_AlphaAssign_realData.R` exploratory Colony comparison now reads `Real_data.Paternity` (sampled fathers only).
- Step 9: Colony times = FL runs again (`Timing.csv`, SNP1–4, checked 8 rows per rep; SNP5 left out); real Colony time = FL run (`Colony_mode` "full likelihood").
- Run locally 12-11 17:3x: processing for SimRep1–10, real, RealMAF03 (all exit 0), then step 9 (exit 0). Colony in `PedigreeReconstruction_results.csv` (assigned / correct, %): SNP1 8–9 / 88–89, SNP2 54–55 / 99.5–99.8, SNP3–4 88–89 / 100, SNP5 none; real 23.6 % (56 of 237; MAF03 57). Before (pairwise): 4.5–41 / 94–98, 100 / 99.7–99.8, 100 / 100, 100 / 100; real 59.1 %. With ProbDad1 ≥ 0.95 SNP2 would drop to 63–70 workers (26–29 %) although all FL assignments at ≥ 160 SNPs are correct.
- **Figure of Colony's three outputs (user, 12-11):** new `Scripts/9b_Compare_Colony_outputs.R <workingDir> [nRep]` → `Colony_outputs_comparison.png` + `.csv` in the project folder. A: sim assignment rate and accuracy per array (mean ± SD of 10 reps) for pairwise paternity, PLS final and FL final (method of each file checked in its `.dat`; FL 50K marked "not finished", empty slot kept). B: real data, workers assigned per output split by the genotype check (computed in the script from `Slov_fM_QC.raw`; clear fit = best DPC ≤ 1 % opposing loci and next-best ≥ 3 × that + 1 point): pairwise 140 = 88 + 52, PLS 113 = 81 + 32, FL 56 = 56 + 0.
- **Validation of the exclusion test (opposing homozygotes worker vs DPC), user asked why to trust it over the software (12-11):** sim rep 1, WithGE 2K (`SNP_4_WithGE_QC.ped`): true DPQ 0–0.08 % opposing loci, the other (sister) DPQs 1.22–4.06 %; best DPQ = true DPQ for 240/240 workers, all clear fits by the rule used for the real data. Real DPC QC (`Slov_fM_QC.raw`): call rate / het B0003548 95.8 / 29.5 %, B0003550 93.3 / 20.7 %, B0003551 98.5 / 25.7 %, B0003552 97.0 / 26.5 % (queens 98.6–99.9 / 26.8–30.1 %) → B0003552's genotype looks normal (B0003549 was the faulty one, removed by QC), so its 1.6–3.1 % with the doubtful workers is not a bad-genotype artefact; it matches the sim sister-DPQ range. Real best-fit distribution has a gap: 88 workers ≤ 0.52 %, 153 ≥ 1.62 %, none between.
- **Pedigree figure with both Colony outputs (user, 12-11):** `2-2_Colony_process_output.R` now also reads `<prefix>.PairwisePaternity` (+ `.PairwiseMaternity` for nOffspring) and writes `nAssigned_Sires_pairwise` / `nCorrect_Sires_pairwise` (sim) and `nAssigned_Sires_pairwise` (real) next to the FL columns; FL columns are NA when there is no FL result (sim SNP5 → pairwise only). Step 9 plots two Colony entries, "Colony final" (FL `.Paternity`, opaque orange) and "Colony pairwise" (same orange, alpha 0.4), with a caption; error bars (mean ± SD) clipped to 0–100 %. Run locally 12-11 (SimRep1–10, real, RealMAF03, then step 9; all exit 0). Real: final 56, pairwise 140 of 237 (MAF03 57 / 149). Sim 16 SNPs WithGE pairwise: 0 workers assigned in 9 of 10 reps, 108 in rep 5 (mean 4.5 %, SD 14 %).

## 36. Rerun check (2026-12-15): nothing stale
- **Real noPed rerun (12-11 10:15–10:23, Main + MAF03, steps 3–8):** all logs free of errors; Beagle 0 duos / 0 trios on all 16 chromosomes for both. Results equal the 12-10 local test: main exactly; MAF03 except Route 2 at sister 0.85 (10.2 vs 10.4 patrilines per queen).
  - Cause of the MAF03 difference: Route 2 breaks score ties with `sample()` and no seed (`5_Haplotype_ParentAssignments_functions.R` lines ~980 and ~1109). MAF03 step 5 had 24 such ties, main 0. So MAF03 Route 2 results are not exactly reproducible run to run.
- **Every script edited since 12-10 has its outputs regenerated after the edit**, except where it doesn't matter:
  - `7_DeterminingPatrilines_functions.R`: only the new `route2_step5_input()` was added, so the earlier step-7 outputs (including the real ones from 10:23) are valid.
  - `2_AlphaAssign_realData.R`: the change is in the exploratory Colony comparison after `save.image`; AlphaAssign outputs are unaffected.
  - `8_Summarise_MS_simData.R` (saved 12:36, outputs 12:34): rerun on a scratchpad copy today gives byte-identical `Opposing_rate_summary.csv` and `MS_excess_summary.csv`.
  - `0a_Compare_real_sim_data_relatedness.R` (09:22:49, outputs 09:22:32): the last edit was a header comment only.
- Checked current: sim step 6 (12-11 12:00–12:01) and 80 step-7 Route 2 noPed files; patriline summary 11:44; MS summary 12:34; Colony processing 18:44–18:47 (script 18:43); step 9 18:49; `9b` 18:24 (script 18:22).
- No rerun needed for 3b, 5b or the relatedness outputs, which don't use the real phasing.

## 37. MS back to the signed mean; opposing-rate table under the MS plot (2026-12-15, user)
- **Step 6** (`6_Checking_Gametic_MendelianSampling_Values_functions.R`, `deviation_summary()`): `*_Mendelian` = signed MS, mean(d) with d = haplotype allele − parent average (was MAD = mean(|d|) from 11-20 to 12-15). The counts (`n_markers`, `n_hom`, `n_opposing`) are unchanged. MAD is rebuilt exactly as 0.5 × (1 − n_hom / n_markers) + n_opposing / n_markers. Step-6 plot axis label changed.
  - Reminder (log 10): the signed MS is ~0 for correct and for swapped haplotypes, so errors show in the opposing rate, not in MS.
- **`8_Summarise_MS_simData.R`:**
  - Density grid covers sim Route 1 + Route 2 + real values (was sim Route 1 only), 1,024 points.
  - Each column (data set) is cut to its own MS range ± 10% (one shared grid, so a free x axis alone did not zoom).
  - x label "Mendelian sampling: mean deviation of the haplotype from the parent average", grey reference line at 0, automatic breaks.
  - The MS-excess section rebuilds MAD from the counts. `MS_excess_summary.csv` is unchanged (max difference 1e-14).
  - **`MS_plot.png` now carries the opposing-rate table underneath:** rows = route + phasing, columns = data sets as in the panels; M/P mean ± SD over replicates; Real without SD. The figure is written at the end of the script.
- **Tested on scratchpad copies:** real step 6 (counts identical to before, old MAD = rebuilt to 3e-17; signed MS maternal mean −0.0002, SD 0.0068; paternal 0.0022 / 0.0076). The MS summary exits 0 and `Opposing_rate_summary.csv` is identical. The sim inputs were still the old MAD files, so the sim panels were not checked with signed values.
- **To run:**
  - From `Scripts/sbatch`: `bash 6_Checking_Gametic_MS_simData_sbatch_loop.sh` (10 jobs, ~50 min on 12-11).
  - Real step 6 for main + RealMAF03 (seconds): `Rscript Scripts/6_Checking_Gametic_MendelianSampling_Values_realData.R <dir> <softwareDir>`.
  - Then `sbatch 8_Summarise_MS_simData_sbatch.sh`.
  - Steps 7–8 patrilines are not affected (they use step 5, not step 6).

## 38. MS plots noPed only; the two peaks of the real paternal MS (2026-12-16, user)
- Cluster run of `8_Summarise_MS_simData.R` with the signed MS (12-16 12:36) OK; then `8_Summarise_MS_simData.R` changed and run locally (12:47, exit 0):
  - `plot_pedigrees <- "noPed"`: `MS_plot.png` and `MS_excess_plot.png` show only Route1_noPed and Route2_noPed; Sim_True is drawn in the noPed rows (in its original recPed/matPed row when that row is shown). Set `plot_pedigrees <- c("recPed", "matPed", "noPed")` for the full comparison. The opposing-rate table under `MS_plot.png` follows the same rows.
  - CSVs unchanged (checked byte-identical): `Opposing_rate_summary.csv` and `MS_excess_summary.csv` keep all phasing pedigrees (new `ms_route_label_all()` for the CSV labels).
  - x axis: three symmetric breaks per column (before only "0" was labelled, and the Real column's edge label ran into the 50K column); opposing-rate explanation wrapped to 3 lines (was cut off); PNG heights scale with the number of rows.
  - The axis titles ("Mendelian sampling", "Density)") were edited by the user in the editor at the same time; not touched.
- **Two peaks of the real Route 1 noPed paternal MS (−0.005 and +0.01) = patrilines, not errors.** Full sisters share the drone's (haploid) paternal haplotype, so they share the paternal MS. Clustering the 118 workers' paternal haplotypes (≥ 0.95 identical, same mother) gives 44 patrilines; **96 % of the variance of the paternal MS is between patrilines**. The +0.01 peak = a few large patrilines (B0003548 × B0003553, 10 workers, +0.0107; B0003550 × B0003583, 5, +0.0104; B0003552 × B0003436, 4, +0.0100; …), the negative side e.g. B0003548 × B0003467 (8, −0.0104). The MS is driven by the parent-heterozygous markers (which DPC allele the drone carries; r = 0.88 with that part) rather than opposing markers (r = 0.45); opposing markers are symmetric (2,668 with +1, 2,565 with −1). Pairs of same-mother workers with ≥ 0.95 identical paternal haplotypes: 23 %, maternal: 0 % (each worker gets her own maternal meiosis). The B0003552 workers are not the cause (mean +0.0013). The sim curves are smoother because each is averaged over 10 replicates and 240 workers (not checked per patriline in the sim).
- Analysis script and outputs in the session scratchpad: `peaks/real_peaks.R`, `real_R1_paternal_MS_perWorker.csv`, `real_R1_paternal_MS_by_patriline.png`.
- **Why the sim shows no peaks (user, 12-16):** same mechanism in the sim (paternal MS variance between true fathers: True 100 %, noPed 2K 95 %, 50K 93–94 %), but the sim has many small patrilines: 240 workers from 111 fathers per rep (mean 2.2 workers per father, max 7; 5 % of workers in patrilines of ≥ 5). Real Route 1: 118 workers in 44 estimated patrilines (mean 2.7, max 10; 40 % of workers in patrilines of ≥ 5) → a handful of large patrilines dominate the real curve and give lumps; the sim curve sums ~111 nearly independent values per rep (and the bold line averages 10 reps). Also explains the real paternal mean of +0.002.
- **4 drones per queen (user, 12-16), quick check, no pipeline run:** paternal MS of a worker = her father drone's genome vs the drone's DPQ, so it was computed from the saved `SimRep*/Data/matingStation_drones.Rdata`, `DPQs.Rdata`, `SP_object.Rdata` (true haplotypes, 2K array after QC = the 1,242 markers of `Sim_NoGE/SNP_4_NoGE_QC.bim`). Per rep: 8 queens × 4 drones drawn from the 200 mating-station drones, 30 workers per queen with a uniformly drawn father (seed 20261216). Validation: recomputed values for the current sim's real fathers equal the stored step-6 True values exactly (max difference 1e-18, on chip 1); on the 2K QC markers the true drone MS correlates 0.93 with the stored noPed NoGE 2K phased paternal MS. **Result:** with 4 drones the single-replicate curves are lumpy / multi-peaked like the real curve; with the current ~14 fathers they are mostly single-peaked. The peaks fall at different places in each replicate, so a mean over replicates stays smooth: the real curve (one data set) has to be compared with single sim replicates. Script/outputs: session scratchpad `peaks/sim_4drones.R`, `sim_4drones_paternal_MS.png/.csv`.
- **Side finding:** the stored step-6 Sim_True values use SP chip 1 (51,200 loci, all markers), not an array, so the Sim_True column of `MS_plot.png` is much narrower (±0.003) than the 2K columns (±0.02) by construction.

## 39. Reviewer: patriline figure "doesn't make sense" — prototype (2026-12-16)
- Problems found in `Patriline_determination_PatSis.png`: "Patriline/DPQ" reference line at 1 is wrong (true value ≈ 14 fathers / ≤ 4 DPQs ≈ 3.5 per queen; the 0.9 bars ≈ 3.6 are right), Route 2 / True panels empty for that row; "% nPatrilines" (over-splitting) and "Father/Sister Group" (merging) each show half the picture; threshold as dodged colour bars; 12 near-duplicate columns; no SD.
- **Prototype (scratchpad `patriline_fig/PatSis_precision_recall.R` → `.png`, `_perRep.csv`; pipeline untouched):** pairwise recall (true full-sister pairs grouped together) and precision (grouped pairs that are full sisters) over same-mother worker pairs, pooled over queens, mean ± SD of 10 reps; x = sister threshold; lines True / 2K / 50K; columns Route 1 / Route 2; noPed phasing, WithGE. Colours: default validated series blue/orange + grey for True, shapes as second cue (paper's green/orange fails the CVD check).
- Results (WithGE; NoGE within 0.5 points recall / 1.5 precision): 2K and 50K recall 100 % up to 0.9, 99.8 / 97.9 % at 0.95, ~0 at 1.00 (every worker alone; 50K precision undefined); precision 6–8 % at 0.75, 80 / 92 % at 0.85, 100 % from 0.9. Route 1 ≈ Route 2. True haplotypes: recall 100 % everywhere, precision 17 % at 0.85 and 89 % at 0.9 — lower than the arrays because the true haplotypes use all 51,200 sites (SP chip 1), on which brother drones look more alike; not a fair "best case" in this figure.
- **New script `Scripts/8b_Plot_Patriline_completeness_purity.R <workingDir> [nRep=10]` (user, 12-16; old figure/script unchanged):** rows patrilines per queen / completeness (= recall) / purity (= precision), columns Route 1 / Route 2, x = sister threshold; sim WithGE noPed 2K/50K + true haplotypes (mean ± SD of 10 reps; patrilines averaged over a rep's 8 queens) and a **Real** line. Real groups are rebuilt from `Real_data/Pipeline/7_DeterminingPatrilines.Rdata` with the step-7 functions (step 7 stores no per-worker groups for real data); the script stops unless they match the stored counts (they do, all routes/thresholds). Real purity = share of grouped same-mother pairs with the same AlphaAssign sire (upper bound; Route 2 only pairs where both have a sire). Outputs in the project root: `Patriline_completeness_purity.png`, `_sim_perRep.csv`, `_summary.csv`. Colours: default validated slots blue/orange/aqua + grey; shapes and a dashed real line as second cue. Ran locally 12-16, exit 0.
  - Real patrilines per queen (1 / 0.95 / 0.9 / 0.85 / 0.75): Route 1 14.8 / 5.5 / 5.4 / 3.5 / 2.4 (≈ 15 workers per queen), Route 2 29.6 / 10.3 / 9.9 / 6.5 / 3.0 (≈ 30). Real purity bound 100 % at 0.85–0.95, 83 % (R1) / 77 % (R2) at 0.75.
  - **Limitation of the bound (checked in the sim):** at 0.85 the true purity is 80–92 % but the sire-based bound is 100 %, because those merges join patrilines whose drones came from the same DPC; at 0.75 bound 33–41 % vs purity 6–8 %. So the real 100 % does not show that the real groups are pure, only that no patrilines of different sires were merged at ≥ 0.85.
- **Revised (user, 12-16): real data in its own figure; measures renamed to error rates.** Script renamed to `Scripts/8b_Plot_Patriline_determination.R <workingDir> [nRep=10]` (the `_completeness_purity` script and its outputs removed). Outputs: `Patriline_determination_sim.png`, `Patriline_determination_real.png`, `Patriline_determination_sim_perRep.csv`, `_summary.csv`, `_real_perQueen.csv`. Definitions (denominator = the true pair type): split full-sister pairs = full-sister pairs not grouped / all full-sister pairs (= 100 − completeness); merged half-sister pairs = half-sister pairs grouped / all half-sister pairs (NOT 100 − purity, whose denominator is the grouped pairs). Real: merged half-sister pairs only for pairs known to be half-sisters (different AlphaAssign sires; 462 pairs in both routes), plus per-queen grey lines for the patriline counts.
  - Sim WithGE (2K / 50K): split 0 up to 0.9, 0.2 / 2.0 % at 0.95, ~100 % at 1.00; merged 0 at ≥ 0.9, 2.3 / 1.1 % at 0.85, 91 / 76 % at 0.75. Different-sire merged half-sisters 0 at 0.85 (all merges there are same-DPC), 88 / 68 % at 0.75. Real merged different-sire half-sister pairs: 0 at ≥ 0.85, 17.7 % (Route 1) / 26.8 % (Route 2) at 0.75.
- **NoGE figure (user, 12-16):** the user restyled `8b_Plot_Patriline_determination.R` (Route_recPed / Route_matPed, "Patrilines per colony", `theme_bw(base_size = 16)`, no caption on the sim figure, output `Patriline_determination_sim_WithGE.png`). Added `sim_plot_data(ge)` (used for both) and `p_sim_noGE <- p_sim %+% sim_plot_data("NoGE")` → `Patriline_determination_sim_NoGE.png` in the same style. Ran 15:05, exit 0. `Patriline_determination_sim.png` (14:59) is the user's earlier WithGE version, now superseded by `_WithGE.png`.
