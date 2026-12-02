# Calculate best donor coverage for each position in each window by merging results from different donors 
# and taking the highest id score

species_list=$1 # list of Hordeum species

while read species ; do

cat relevant_coverage_${species}_vs_{paspa_nota,paspa_vag,pani_hall,seta_ita}.bed | sort -k1,1 -k2,2n > relevant_coverage_${species}_vs_donors.bed

# collect best score for each position, then write out continuous (with same score) intervals

awk -v OFS='\t' '{
    for (i = $2; i < $3; i++) {
        if (!(($1, i) in best) || best[$1, i] < $5) {
            best[$1, i] = $5;
            name[$1, i] = $4;
        }
    }
}
END {
    prev_chr = ""; prev_start = -1; prev_end = -1; prev_name = ""; prev_score = "";
    for (key in best) {
        split(key, arr, SUBSEP);
        chr = arr[1]; pos = arr[2];
        score = best[key];
        name_val = name[key];
	
	print chr, pos, pos+1, name_val, score
    }

}' relevant_coverage_${species}_vs_donors.bed | sort -k1,1 -k2,2n | awk -v prev_chr="" -v prev_start=-1 -v prev_end=-1 -v prev_name="" -v prev_score="" -v OFS='\t'  '{

	chr=$1; pos=$2; end=$3; name=$4; score=$5;
	if (chr == prev_chr && pos == prev_end && score == prev_score) {
            prev_end++;
        } else {
            if (prev_start != -1) {
                print prev_chr, prev_start, prev_end, prev_name, prev_score;
            }
            prev_chr = chr; prev_start = pos; prev_end = end; prev_name = name; prev_score = score;
        }
}
END {print prev_chr, prev_start, prev_end, prev_name, prev_score}' > best_coverage_${species}_donors.bed

done < $species_list
