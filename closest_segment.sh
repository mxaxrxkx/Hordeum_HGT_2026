source ~/toolbox.sh
start

module load bedtools

while read species ; do

if [ ${species:0:1} == "#" ] ; then continue ; fi

f=${species}_window_coverage_positive_subtracted_filtered_merged.bed
segments=segments_dir/${species}*_segments.bed

bedtools closest -a $f -b $segments -d > ${species}_merged_35k_covered_closest

done < hordeum_species

end
