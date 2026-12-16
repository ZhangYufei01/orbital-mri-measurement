# T1WI

The landmark detection and point-to-line distance calculations in [T1.py](T1.py) are based on earlier code by [@guest0417](https://github.com/guest0417).

## Measurement

On axial T1WI, proptosis is the perpendicular distance from the anterior surface of the globe to the line connecting the anterior margins of the two zygomatic bones ([Çakmak and Burakgazi, 2022, Fig. 1](https://dergisi.org/retinavitreus/pdf.php?id=2136&l=en#page=2)).

The script selects each eye's largest-area slice as its reference slice and measures both eyes on that slice. It uses the anterior-facing normal to the line connecting the two globe centroids to locate the most anterior points of the segmented globes and zygomatic bones.

## Usage

Run from the repository root:

```text
python T1WI/T1.py -i data/T1WI/masks -o results/T1WI -w 1
```

Input: axial segmentation masks with background `0`, eyeball `8`, and bony reference structures `9`. Use `-e` and `-c` to change the two structure labels; `-w` sets the worker count.

## Output

`analysis_report.json` contains a `results` list with measurements for each reference slice.

- Left eye at its own reference slice: `measurements.ref_L.eye_L_to_cheekline_distance_mm`.
- Right eye at its own reference slice: `measurements.ref_R.eye_R_to_cheekline_distance_mm`.
- For a shared reference slice, read both eye values from the same `ref_L` or `ref_R` node.
- Layer indices are zero-based. Distance suffixes `_px` and `_mm` indicate pixels and millimeters. Check for missing or `null` measurements.

## Input Notes

Use equal in-plane pixel spacing in millimeters. After the script swaps axes 0 and 1, lower column indices must correspond to the right side, decreasing row indices to the anterior direction, and axis 2 to axial slices. The script does not automatically reorient images using the affine.
