module load minimap2

# The genomes of Hordeum species are divided into 150bp windows and mapped onto donor references using minimap2
# Donors used here: Paspalum notatum and vaginatum, Panicum hallii, Setaria italica

ref_dir=$1
hordeum_dir=$2
hordeum=$3 # list of hordeum species given directly (not in a file), could be reworked (change for cycles into while read)

declare -A donors

donors["paspa_nota"]=P_notatum.mmi
donors["paspa_vag"]=P_vaginatum.mmi
donors["pani_hall"]=P_hallii.mmi
donors["seta_ita"]=S_italica.mmi

# Prepare donor databases

for d in ${!donors[@]} ; do
donor=${donors[$d]}
minimap2 -t 40 -d $(basename ${donor/.fa/.mmi}) $donor
done

module unload minimap2
module load bedtools # incompatible dependencies

# Prepare 150bp files

for h in ${hordeum[@]} ; do

f=$hordeum_dir/$h.fa

# chromosome size file
awk -v OFS='\t' '/chr/ {print $1,$2}' $f.fai > $f.chrom_size

# 150bp windows
bedtools makewindows -g $f.chrom_size -w 150 > ${f/.fa/_150.bed}
bedtools getfasta -fi $f -bed ${f/.fa/_150.bed} -fo ${f/.fa/_150.fa}

done

module unload bedtools
module load minimap2

# minimap
for h in ${hordeum[@]} ; do

f=$hordeum_dir/${h}_150.fa
sp=${h%_*}

for d in ${!donors[@]} ; do

donor=${donors[$d]}
minimap2 -t 40 -o out-mini-${sp}-vs-$d $donor $f

done

done
