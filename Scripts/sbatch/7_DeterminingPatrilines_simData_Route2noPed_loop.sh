#!/bin/bash
# Step 7, simulated data: only Route 2 on the noPed phasing (added 2026-12-11), all replicates.
# Needs Pipeline/5_Haplotype_ParentAssignments_noPed.RData in every SimRep (noPed step 5, both routes).
# Outputs Pipeline/7_<PatType>_<GE>_SNP<arr>_Route2_noPed.Rdata. Jobs: 10 reps x 2 GE x 2 arrays x 2 PatTypes = 80.
# Run from Scripts/sbatch:  bash 7_DeterminingPatrilines_simData_Route2noPed_loop.sh

nRep=10

for rep in $(seq 1 ${nRep})
do
    for GETYPE in "NoGE" "WithGE"
    do
        for SNPARRAY in "2k" "50k"
        do
            for PATTYPE in "PatSis" "PatFatSis"
            do
                job=sbatch_reps/7_DeterminingPatrilines_${PATTYPE}_Route2_sbatch_${rep}_${GETYPE}_${SNPARRAY}_noPed.sh
                sed -e "s/_REP_/${rep}/g" -e "s/_GETYPE_/${GETYPE}/g" -e "s/_SNPARRAY_/${SNPARRAY}/g" \
                    -e "s/_TRUEDATA_/FALSE/g" -e "s/_PHASING_/noPed/g" \
                    7_DeterminingPatrilines_${PATTYPE}_Route2_sbatch.sh > ${job}
                sbatch ${job}
            done
        done
    done
done
