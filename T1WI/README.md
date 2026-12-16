# T1WI

The landmark detection and point-to-line distance calculations in [T1.py](T1.py) are based on earlier code by [@guest0417](https://github.com/guest0417).

## Usage

Run from the repository root:

```text
python T1WI/T1.py -i data/T1WI/masks -o results/T1WI -w 1
```

Input: axial segmentation masks with background `0`, eyeball `8`, and bony reference structures `9`. Use `-e` and `-c` to change the two structure labels; `-w` sets the worker count.

## Output

`analysis_report.json` contains a `results` list. Each eye's largest-area slice defines its reference slice. Both eyes are measured against the line connecting the anterior bony reference points on that slice.

- Left eye at its own reference slice: `measurements.ref_L.eye_L_to_cheekline_distance_mm`.
- Right eye at its own reference slice: `measurements.ref_R.eye_R_to_cheekline_distance_mm`.
- For a shared reference slice, read both eye values from the same `ref_L` or `ref_R` node.
- Layer indices are zero-based. Distance suffixes `_px` and `_mm` indicate pixels and millimeters. Check for missing or `null` measurements.

## Input Notes

Use equal in-plane pixel spacing in millimeters. After the script swaps axes 0 and 1, lower column indices must correspond to the right side, decreasing row indices to the anterior direction, and axis 2 to axial slices. The script does not automatically reorient images using the affine.
