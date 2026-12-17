#!/bin/bash
# Step 7, all simulated replicates.
# Route 1 runs on three phasing pedigrees: recPed (main step 5; output names unchanged), matPed and noPed
# (extra step-5 files; outputs Pipeline/7_<PatType>_<GE>_SNP<arr>_Route1_<phasing>.Rdata).
# Route 2 runs on matPed (main step 5; output names unchanged) and noPed (since 2026-12-11; outputs
# Pipeline/7_<PatType>_<GE>_SNP<arr>_Route2_noPed.Rdata). Only the new Route-2 noPed jobs: 7_DeterminingPatrilines_simData_Route2noPed_loop.sh
# Jobs: 10 reps x 2 GE x 2 arrays x 2 PatTypes x (3 Route-1 + 2 Route-2) = 400, plus 40 SimTrue.

nRep=10

for rep in $(seq 1 ${nRep})
do
    for GETYPE in "NoGE" "WithGE"
    do
        for SNPARRAY in "2k" "50k"
        do
            for PATTYPE in "PatSis" "PatFatSis"
            do
                for ROUTE in "Route1" "Route2"
                do
                    if [ "${ROUTE}" == "Route1" ]; then PHASINGS="recPed matPed noPed"; else PHASINGS="matPed noPed"; fi
                    for PHASING in ${PHASINGS}
                    do
                        job=sbatch_reps/7_DeterminingPatrilines_${PATTYPE}_${ROUTE}_sbatch_${rep}_${GETYPE}_${SNPARRAY}_${PHASING}.sh
                        sed -e "s/_REP_/${rep}/g" -e "s/_GETYPE_/${GETYPE}/g" -e "s/_SNPARRAY_/${SNPARRAY}/g" \
                            -e "s/_TRUEDATA_/FALSE/g" -e "s/_PHASING_/${PHASING}/g" \
                            7_DeterminingPatrilines_${PATTYPE}_${ROUTE}_sbatch.sh > ${job}
                        sbatch ${job}
                    done
                done
            done
        done
    done
done

# SimTrue (true haplotypes; the GE, SNP-array and phasing arguments are ignored by the R scripts)
for rep in $(seq 1 ${nRep})
do
    for PATTYPE in "PatSis" "PatFatSis"
    do
        for ROUTE in "Route1" "Route2"
        do
            if [ "${ROUTE}" == "Route1" ]; then PH=recPed; else PH=matPed; fi
            job=sbatch_reps/7_DeterminingPatrilines_${PATTYPE}_${ROUTE}_sbatch_${rep}_SimTrue.sh
            sed -e "s/_REP_/${rep}/g" -e "s/_SNPARRAY_/SimTrue/g" -e "s/_TRUEDATA_/TRUE/g" \
                -e "s/_GETYPE_/TrueHap/g" -e "s/_PHASING_/${PH}/g" \
                7_DeterminingPatrilines_${PATTYPE}_${ROUTE}_sbatch.sh > ${job}
            sbatch ${job}
        done
    done
done
