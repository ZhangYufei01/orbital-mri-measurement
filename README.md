# Orbital MRI Automatic Measurement Code

This repository contains code for automated orbital measurements. Use is limited to non-commercial research, teaching, and reproduction of published research results. See [LICENSE](https://github.com/ZhangYufei01/orbital-mri-measurement/blob/main/LICENSE) for the full terms. The code is source-available under a restricted license, not an OSI-approved open-source license.

## Repository Structure

| Directory | Scripts | Measurements |
| --- | --- | --- |
| T1WI | T1.py | Automated proptosis measurements using left- and right-eye reference slices |
| T2WI | T2.py, ratio.py | Long-axis length, short-axis length, cross-sectional area, and normalized signal intensity (nSI) |
| 3D bSSFP | 3D.py | Bilateral voxel counts and structural volumes |

## Acknowledgments

We thank [@guest0417](https://github.com/guest0417) for sharing earlier code and for helping us develop the [T2WI measurement scripts](T2WI/README.md). Our [T1WI proptosis measurement](T1WI/README.md) draws on that earlier code to locate the anterior points of the globes and zygomatic bones and measure the perpendicular distance from each globe's anterior point to the interzygomatic line.

## Method References

- **[T1WI](T1WI/README.md) · Interzygomatic reference line for proptosis.** Çakmak Aİ, Burakgazi G. [Determination of Systemic and Local Causes of Orbital Proptosis Diagnosed by Neuroradiological Modalities](https://doi.org/10.37845/ret.vit.2022.31.42). *Retina-Vitreus*. 2022;31:243–250. See [Figure 1](https://dergisi.org/retinavitreus/pdf.php?id=2136&l=en#page=2).
- **[T2WI](T2WI/README.md) · Principal component analysis (PCA) via singular value decomposition (SVD).** Jolliffe IT, Cadima J. [Principal component analysis: a review and recent developments](https://doi.org/10.1098/rsta.2015.0202). *Philosophical Transactions of the Royal Society A*. 2016;374:20150202.

## Installation and Usage

Create a separate Python 3.10 environment, then run the following command from the repository root:

```text
python -m pip install -r requirements.txt
```

The README in each modality directory provides commands and output field descriptions. The `data` and `results` paths in the examples are placeholders; replace them with your own directories. Use separate input and output directories, and exclude unrelated NIfTI files from the input directories.

`requirements.txt` specifies dependencies for a standalone installation. `TESTED_ENVIRONMENT.txt` records the local environment used for testing; it is not a lock file for the installation requirements. A fresh online installation has not been tested. The scripts do not require PyTorch, CUDA, nnU-Net, or a GPU.

## Input Requirements and Limitations

- Inputs must be three-dimensional `.nii` or `.nii.gz` files. Segmentation masks must use integer labels, with `0` representing the background.
- A script may exit with code `0` while individual cases have `status=failed`. Check per-case status, missing fields, and `null` values rather than relying solely on the process exit code. Some scripts also produce empty results when the input directory is empty or no matching files are found.

## Verification

`synthetic_smoke_test.py` generates temporary synthetic NIfTI files only; it does not use patient data. Run:

```text
python synthetic_smoke_test.py
```

The tests cover all four command-line entry points, T1 distances, T2 cross-sectional areas, axis lengths and nSI, and 3D volumes.
