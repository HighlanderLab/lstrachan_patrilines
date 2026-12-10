# Test scripts from the 2026-11-20 session

Copied from the session scratchpad so they survive. All expect a SimRep1 step-5 workspace folder as
`<repDir>` containing `Pipeline/5_Haplotype_ParentAssignments.RData` (use `SimRep1` directly).
Each R process needs ~3 GB: run at most 2 at a time.

- `power_mean_logspace.diff` / `functions_new.R`: item 10, log-space `power_mean()` for
  `5_Haplotype_ParentAssignments_functions.R` (NOT applied yet; `functions_new.R` is the full file).
- `run_one.R <old|new> <route1|route2> <NoGE_SNP50k|WithGE_SNP50k> <repDir> <dirWithFunctionsFiles>`:
  item 10 old vs new flipping, scored against true haplotypes. Needs `functions_old.R` (= current
  `5_..._functions.R`) and `functions_new.R` in the last directory.
- `test7b.R <functionsFile> <label> <repDir> <out.rds>`: item 4/7 step-7 clustering on 3 queens.
  Old functions: `git -c safe.directory=$PWD show HEAD:Scripts/7_DeterminingPatrilines_functions.R`.
- `pat_diag.R`, `pat_diag2.R <repDir>`: phased vs true haplotype similarity (bug-B check).
- `test6b.R`, `sign_check.R`, `mad_demo.R`: step-6 MAD / opposing-rate / signed-mean checks.
