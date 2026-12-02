# Filter minimap results (150bp windows made from whole Hordeum species genomes x donors (panicoids) and H. vulgare)
# Filtering criteria: hit length > 75bp, primary hits
# Format into bed file

hordeum_species=$1 # file with names of Hordeum species

while read species ; do

for f in out-mini*$species* ; do

donor=${f#*vs-}

awk -v OFS='\t' -v donor=$donor '((($4-$3)>=75) && ($13=="tp:A:P")) {split($1, a, "[:-]"); chr=a[1]; start=a[2]; print chr,start+$3,start+$4,donor,$10/$11}' $f >> coverage_${species}_vs_$donor.bed

done

done < $hordeum_species
