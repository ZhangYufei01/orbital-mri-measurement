# T2WI

We thank [@guest0417](https://github.com/guest0417) for helping us develop the T2WI measurement code.

Run all commands from the repository root. `-w` sets the worker count.

## Morphology

The script estimates the principal directions of each region by applying principal component analysis (PCA) to its pixel coordinates. It computes these directions by singular value decomposition (SVD) of the centered coordinate matrix ([Jolliffe and Cadima, 2016, Section 2](https://doi.org/10.1098/rsta.2015.0202)).

The long diameter is the projection span along the first principal direction. To measure the short diameter, the script scans narrow strips along the long axis and takes the maximum perpendicular span within a strip. If no positive local span is found, it uses the perpendicular projection span of the whole region.

```text
python T2WI/T2.py -i data/T2WI/masks -o results/T2WI -w 1
```

Input: segmentation masks with labels `1` inferior rectus, `2` medial rectus, `3` superior rectus, `4` lateral rectus, `6` lacrimal gland, and `8` eyeball. Background is `0`. Use `-e` and `-l` to change the eyeball and lacrimal labels.

Output: `T2_analysis_report.json`. Each case contains `measurements.ref_L` and `ref_R`, using the corresponding eye's retrobulbar reference slice for muscles and largest-area slice for the lacrimal gland. Each node's `raw` contains bilateral structures. For side-specific reference slices, select `_L` entries from `ref_L` and `_R` entries from `ref_R`.

Main fields: `long_axis_mm`, `short_axis_mm`, and `area_mm2`. Area is the region's pixel count multiplied by in-plane pixel area. Muscle measurements use the largest component on each side; lacrimal measurements combine that side's components. Regions with fewer than five pixels may have no measurements.

## Normalized Signal Intensity (nSI)

```text
python T2WI/ratio.py -i data/T2WI/images -s data/T2WI/masks -o results/T2WI -w 1
```

Input: MRI images and masks on the same voxel grid. Label `9` is the white-matter reference; change it with `-r`. Images named `case001.nii.gz` or `case001_0000.nii.gz` match `case001.nii.gz` masks. Avoid additional periods in case names; unmatched files are skipped.

Output: `ratio_report.json`, a list of cases. Within `measurements`, `raw` contains mean target ROI signals, `metadata.global_ref` is the shared reference mean, and `ratio` contains dimensionless nSI values (target mean / reference mean).

## Input Notes

- After swapping axes 0 and 1, lower column indices must correspond to the right side and axis 2 to coronal slices. No affine-based reorientation is performed. Use spacing in millimeters.
- The reference ROI must exist and have a nonzero mean. Missing references fall back to `1.0`, which does not yield valid normalized measurements.
- Slice indices are zero-based. Morphology and signal scripts use different reference-slice selection logic; check each output's `muscle_layer` rather than assuming identical slices.
