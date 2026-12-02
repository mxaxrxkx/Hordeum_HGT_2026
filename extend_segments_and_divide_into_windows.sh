module load bedtools

# The segments = identified HGT genes grouped together if up to 100kb apart (otherwise just the gene)
# This scripts extends them by 500 kb on each size and then divides the extended segments into 1kb windows
# Later those windows are cross-checked with minimap results to calculate donor and H. vulgare coverage

segment_dir=$1
species_list=$2

while read species ; do

awk -v OFS='\t' 'function max(x,y) {if (x>y) return x; else return y} {$2=max(0,$2-500000); $3+=500000; print $0}' $segment_dir/${species}*_segments.bed > ${species}_segments_extended.bed
bedtools merge -i ${species}_segments_extended.bed > ${species}_segments_extended_merged.bed
bedtools makewindows -b ${species}_segments_extended_merged.bed -w 1000 > ${species}_segments_extended_windows.bed

done < $species_list
