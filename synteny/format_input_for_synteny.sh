# Preparing the files for next script (form_anchors.sh)

conda init
conda activate jcvi

species_list=$1

while read sp ; do

python -m jcvi.formats.gff bed --type=mRNA --key=ID $sp.gff -o $sp.bed
python -m jcvi.formats.fasta format $sp.fa $sp.cds

done < $species_list
