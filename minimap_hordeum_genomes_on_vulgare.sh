module load minimap2

# Hordeum genomes are divided into 150bp windows and mapped on H. vulgare genome using minimap

vulgare_genome=$1
hordeum_dir=$2

# Prepare vulgare database
minimap2 -d H_vulgare.mmi $vulgare_genome

module unload minimap2
module load bedtools # incompatible dependencies

# Prepare 1kbp files
for f in $hordeum_dir/*[^b].fa ; do

# chromosome size file
#awk -v OFS='\t' '/chr/ {print $1,$2}' $f.fai > $f.chrom_size

# 150bpbp windows
bedtools makewindows -g $f.chrom_size -w 150 > ${f/.fa/_150.bed}
bedtools getfasta -fi $f -bed ${f/.fa/_150.bed} -fo ${f/.fa/_150.fa}

done

module unload bedtools
module load minimap2

# minimap
for f in $hordeum_dir/Hordeum_*150.fa ; do

sp=$(basename ${f%_*})

minimap2 -t 40 -o out-mini-${sp}-vs-hvul H_vulgare.mmi $f

done
