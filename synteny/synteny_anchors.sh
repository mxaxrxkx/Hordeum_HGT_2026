# Identify synteny anchors 

conda activate jcvi

sp=$1
subj_sp=$2
python -m jcvi.compara.catalog ortholog $sp $subj_sp --no_strip_names

