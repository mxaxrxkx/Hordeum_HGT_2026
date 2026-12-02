# Formatting for later analysis - specifying which window do each the coverage hits belong to

module load bedtools

species_list=$1

while read species ; do

bedtools intersect -sorted -wao -a ${species}_segments_extended_windows.bed -b best_coverage_${species}_donors.bed > ${species}_donor_coverage_of_windows
bedtools intersect -sorted -wao -a ${species}_segments_extended_windows.bed -b best_coverage_${species}_hvul.bed > ${species}_hvul_coverage_of_windows

done < $species_list
