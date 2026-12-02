# This scripts processes the window (1kb) donor vs H. vulgare coverage data

# The windows are sorted into positive and negative based on the calculated window coverage
# Positive coverage means minimap hits from panicoid donors with average higher identity and length than from H. vulgare
# Negative coverage is the reverse or just lack of panicoid hits
window_coverage=$1

awk -v OFS='\t' '(NR>1) && ($6<0)' $f > ${f}_negative
awk -v OFS='\t' '(NR>1) && ($6>0)' $f > ${f}_positive
source ~/toolbox.sh
start

# The positive windows are merged within distance 20kb
module load bedtools

for f in *positive ; do

sort -k 1,1 -k 2,2n $f | cut -f 1-3 > ${f}.bed # format into bed
bedtools merge -sorted -d 20000 -i $f.bed > ${f}_merged.bed

done

# Then the negative windows are substracted from that
for f in *negative ; do

sort -k 1,1 -k 2,2n $f | cut -f 1-3 > ${f}.bed # format into bed

done

for f in *positive_merged.bed ; do

bedtools subtract -sorted -a $f -b ${f/positive_merged/negative} > ${f/merged/subtracted}

done

