## Identification of horizontally acquired DNA regions

### 1. Sequence mapping and identity estimation

To estimate sequence similarity to the putative donor and *H. vulgare*
genomes, segments containing HGT genes are extended and divided into
windows. Sequence alignments are subsequently filtered and processed,
and the best-coverage hits are assigned to individual windows.

The following scripts are used:

1. `extend_segments_and_divide_into_windows.sh`
2. `minimap_hordeum_genomes_on_donors.sh`
3. `minimap_hordeum_genomes_on_vulgare.sh`
4. `filter_and_format_minimap_results.sh`
5. `extract_minimap_hits_in_HGT_extended_segments.sh`
6. `donor_get_best_coverage.sh`
7. `H_vulgare_get_best_coverage.sh`
8. `assign_best_coverage_hits_to_windows.sh`

### 2. Window-based calculations and region characterisation

Window-level coverage and sequence similarity are calculated using
the processed alignment data. Subsequent processing includes merging,
subtraction, and filtering of genomic intervals, followed by final
merging to delineate horizontally acquired DNA regions.

The following scripts and Jupyter notebooks are used:

1. `hgt_segment_window_calculate_coverage.ipynb`
2. `process_window_coverage_data.sh`
3. `closest_segment.sh`
4. `hgt_segment_window_filter_regions.ipynb`
5. `merge_filtered_regions.sh`

The final output consists of genomic intervals representing the
estimated boundaries of horizontally acquired DNA regions.

## Synteny analysis

Scripts used for preparing input files and identifying syntenic anchors
are located in the `synteny/` directory.

The scripts are used in sequential order:

1. [`format_input_for_synteny.sh`](synteny/format_input_for_synteny.sh)
2. [`synteny_anchors.sh`](synteny/synteny_anchors.sh)

## rDNA analysis

1. ['barrnap.sh'](rDNA_analysis/barrnap.sh)

## TE analysis

1. ['infer_distance_threshold.py'](te_analysis/infer_distance_threshold.py)
2. ['plotTEphylo_get_origin.py'](te_analysis/plotTEphylo_get_origin.py)
3. ['te_origin_lowmem.py'](te_analysis/te_origin_lowmem.py)

