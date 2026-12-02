module load bedtools

# Extract minimap hits (both with donors and H. vulgare) that fall into extended segments 

species_list=$1

while read species ; do

for f in coverage_${species}*bed ; do

sort -k 1,1 -k 2,2n $f > sorted_$f # pre-sorting is needed due to the size of bed file
bedtools intersect -sorted -u -a sorted_$f -b ${species}_segments_extended.bed > relevant_$f

done

done < $species_list
