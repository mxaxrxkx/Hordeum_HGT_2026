# Filtered regions were merged into final regions (and then given ids e.g.Region1 etc.)
# Merging within 35kb

module load bedtools

f=$1
bedtools merge -sorted -d 35000 -i $f > ${f/.bed/_merged.bed}
