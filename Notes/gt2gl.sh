#!/bin/bash
# Usage: gt2gl.sh in.vcf(.gz) out.vcf.gz epsilon
in=$1; out=$2; e=$3
( [[ $in == *.gz ]] && zcat "$in" || cat "$in" ) |
awk -v e="$e" 'BEGIN{OFS="\t"; a=log(1-e)/log(10); b=log(e/2)/log(10)}
  /^##/ {print; next}
  /^#CHROM/ {print "##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"log10 GL from hard calls, error=" e "\">"; print; next}
  { $9="GT:GL"
    for(i=10;i<=NF;i++){
      split($i,x,/[\/|]/)
      if(x[1]=="." || x[2]==".") gl="0,0,0"
      else { d=x[1]+x[2]; gl=(d==0 ? a","b","b : (d==1 ? b","a","b : b","b","a)) }
      $i=$i":"gl }
    print }' | bcftools view -Oz -o "$out"
bcftools index -t -f "$out"
