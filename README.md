# Online Data for "Intranasal Oxytocin Shifts Amygdala Functional Connectivity Toward Healthy Levels in Psychosis During Facial Emotion Recognition"

participant_data.csv -> one row per participant (57), with age, meanFD, the 12 measures tested and the mean connectivity of each cluster. Empty cells are missing values.

Groups: 1 = PBO (patients under placebo, n = 18), 2 = OT (patients under oxytocin, n = 18), 3 = HC (healthy controls under placebo, n = 21).

## associations
posthoc_group_comparisons.csv -> group comparisons of each cluster (Table 2).
with_outliers and no_outliers -> associations between the measures (rows) and the 13 clusters tested (columns) (Table 3), with outliers kept or removed (|z| >= 2.5 within group, set to missing; listed in no_outliers/cells_removed.csv). G1, G2, G3 = the groups above; rvals = partial r; pvals_FDR_BKY = FDR-corrected across the 12 measures of each cluster.

## group_maps
CONN second-level output for the 15 clusters of Table 2: .nonthr.nii = unthresholded t map, .Table.tsv = cluster statistics, .anat.txt = regions. clusters.csv -> panel, map, peak and size of each cluster. Direction is PBO minus OT (df = 32) or PBO minus HC (df = 35), the opposite sign of the paper's figures.

## code
Run from the code folder.
associations.R -> associations, needs participant_data.csv.
outliers.R -> removes outliers, then run `Rscript associations.R ../associations/no_outliers participant_data_no_outliers.csv`.
adjusted_values.py -> adjusted_values.csv, needs participant_data.csv.
panels.csv -> panel letters and peak coordinates.
boxplots.R -> generates boxplots, needs adjusted_values.csv and panels.csv.
posthoc_group_comparisons.sps -> group comparisons (SPSS), needs participant_data.csv.
