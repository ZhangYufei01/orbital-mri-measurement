# 3D bSSFP

## Usage

Run from the repository root:

```text
python "3D bSSFP/3D.py" -i "data/3D bSSFP/masks" -o "results/3D bSSFP" -w 1
```

Input: three-dimensional segmentation masks. Default labels are `1` inferior rectus, `2` medial rectus, `3` superior rectus, `4` lateral rectus, `5` fat, `6` lacrimal gland, `7` optic nerve, and `8` eyeball. Background is `0`. Other positive labels are also measured when present.

The eyeball label defines the left-right boundary; change it with `-e`. **Eyeball volume is excluded from the output.** `-w` sets the worker count.

## Output

`volume_report_bilateral.json` contains a `file_results` list. Each case's `label_stats` contains bilateral measurements:

- `voxel_count`: number of voxels.
- `volume_mm3`: voxel count multiplied by the product of all three voxel spacings.
- `volume_ml`: `volume_mm3 / 1000`.
- `side`: `R` or `L`.

## Input Notes

Use voxel spacing in millimeters. After swapping axes 0 and 1, lower column indices must correspond to the right side. No affine-based reorientation is performed.

Use voxel counts and volumes as the primary outputs. Auxiliary `centroid_mm` values are spacing-scaled array coordinates, not world coordinates, and retain the original spacing order after the axis swap. `largest_component_voxels` currently stores the total count for that side, not the largest connected component's count.
