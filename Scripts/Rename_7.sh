for f in 7_*.R; do
    new=$(echo "$f" \
        | sed -E 's/_R1_/_PatFatSis_/g; s/_R2_/_PatSis_/g; s/Haplo1/Route1/g; s/Haplo2/Route2/g')
    
    mv "$f" "$new"
done
