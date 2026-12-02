# Basic rDNA annotation, Hordeum genome as input

# If you get nhmmer error about inability to guess alphabet, it probably means that not all nucleotides are represented 
# in the first few hundreds bp
# A workaround is to change first four bases of problematic genome to GATC

module load mambaforge
mamba activate barrnap

f=$1

barrnap --kingdom euk --threads 15 < $f > ${f/_barrnap.fa/_rna.gff3}

done
