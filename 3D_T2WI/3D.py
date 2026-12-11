#!/usr/bin/env python3
import argparse
import json
from datetime import datetime
from dataclasses import dataclass
from pathlib import Path
from typing import Tuple, List, Dict, Any
from concurrent.futures import ProcessPoolExecutor, as_completed

import nibabel as nib
import numpy as np
from scipy import ndimage
from tqdm import tqdm

DEFAULT_LABELS = {
    1: "Inferior rectus muscle", 2: "medial rectus muscle", 3: "superior rectus muscle", 4: "lateral rectus muscle",
    5: "fat", 6: "Lacrimal gland", 7: "Optic nerve", 8: "eyeball",
    9: "bone", 10: "X"
}


@dataclass
class VoxelInfo:
    spacing_x: float
    spacing_y: float
    spacing_z: float
    voxel_volume_mm3: float

    def to_dict(self):
        return {'spacing_x': float(self.spacing_x), 'spacing_y': float(self.spacing_y),
                'spacing_z': float(self.spacing_z), 'voxel_volume_mm3': float(self.voxel_volume_mm3)}


@dataclass
class LabelStats:
    label_id: int
    label_name: str
    side: str
    voxel_count: int
    volume_mm3: float
    volume_ml: float
    centroid_voxel: Tuple[float, float, float]
    centroid_mm: Tuple[float, float, float]
    bounding_box: Dict[str, Tuple[int, int]]
    num_components: int
    largest_component_voxels: int
    percentage_of_total: float

    def to_dict(self):
        return {
            'label_id': int(self.label_id), 'label_name': str(self.label_name), 'side': str(self.side),
            'voxel_count': int(self.voxel_count), 'volume_mm3': float(self.volume_mm3),
            'volume_ml': float(self.volume_ml),
            'centroid_voxel': self.centroid_voxel, 'centroid_mm': self.centroid_mm,
            'bounding_box': {k: (int(v[0]), int(v[1])) for k, v in self.bounding_box.items()},
            'num_components': int(self.num_components), 'largest_component_voxels': int(self.largest_component_voxels),
            'percentage_of_total': float(self.percentage_of_total)
        }


def analyze_label_bilateral(data: np.ndarray, lid: int, name: str, voxel_info: "VoxelInfo",
                            total_nonzero: int, mid_x: float) -> list:
    # 以 mid_x 为左右分界，分别统计同一标签在左/右侧的体积、质心、外接框等
    mask = (data == lid)
    if not np.any(mask):
        return []

    H, W, D = data.shape
    x_coords = np.arange(W)
    results = []

    for side, cond in [('R', x_coords < mid_x), ('L', x_coords >= mid_x)]:
        side_mask = mask.copy()
        side_mask[:, ~cond, :] = False

        voxel_count = int(np.sum(side_mask))
        if voxel_count == 0:
            continue

        vol_mm3 = float(voxel_count * voxel_info.voxel_volume_mm3)
        coords = np.argwhere(side_mask)

        c_v = tuple(round(float(x), 2) for x in coords.mean(axis=0))
        c_m = (round(c_v[0] * voxel_info.spacing_x, 2), round(c_v[1] * voxel_info.spacing_y, 2),
               round(c_v[2] * voxel_info.spacing_z, 2))

        bbox = {'x': (int(coords[:, 0].min()), int(coords[:, 0].max())),
                'y': (int(coords[:, 1].min()), int(coords[:, 1].max())),
                'z': (int(coords[:, 2].min()), int(coords[:, 2].max()))}

        _, n_comp = ndimage.label(side_mask)
        pct = round((voxel_count / total_nonzero * 100), 2) if total_nonzero > 0 else 0.0

        results.append(
            LabelStats(lid, f"{name}_{side}", side, voxel_count, vol_mm3, vol_mm3 / 1000.0,
                       c_v, c_m, bbox, n_comp, voxel_count, pct)
        )
    return results


def process_single_file(filepath: Path, label_names: dict, eyeball_label: int) -> dict:
    try:
        nii = nib.load(str(filepath))
        data = np.swapaxes(nii.get_fdata(), 0, 1)

        zooms = nii.header.get_zooms()[:3]
        sx, sy, sz = float(zooms[0]), float(zooms[1]), float(zooms[2])
        voxel_info = VoxelInfo(sx, sy, sz, sx * sy * sz)

        eye_mask = (data == eyeball_label)
        pixels_per_layer = np.sum(eye_mask, axis=(0, 1))
        if pixels_per_layer.max() == 0:
            return {'filename': filepath.name, 'status': 'failed', 'message': "未找到眼球"}

        # 在眼球面积最大的那一层上，用两只眼球质心的横坐标中点定左右分界线
        max_z = int(np.argmax(pixels_per_layer))
        slice_2d = data[:, :, max_z]
        labeled, n = ndimage.label((slice_2d == eyeball_label).astype(np.uint8))
        if n < 2:
            mid_x = data.shape[1] / 2
        else:
            c1 = ndimage.center_of_mass(labeled == 1)
            c2 = ndimage.center_of_mass(labeled == 2)
            mid_x = (c1[1] + c2[1]) / 2

        total_nonzero = int(np.sum((data > 0) & (data != eyeball_label)))
        unique_lids = [int(l) for l in np.unique(data) if l > 0 and l != eyeball_label]

        all_stats = []
        for lid in unique_lids:
            all_stats.extend(
                analyze_label_bilateral(data, lid, label_names.get(lid, f"L{lid}"), voxel_info, total_nonzero, mid_x)
            )

        return {
            'filename': filepath.name, 'status': 'success',
            'dimensions': [int(d) for d in data.shape], 'voxel_info': voxel_info.to_dict(),
            'mid_x': float(mid_x), 'label_stats': [s.to_dict() for s in all_stats]
        }
    except Exception as e:
        return {'filename': filepath.name, 'status': 'failed', 'message': str(e)}


def main():
    parser = argparse.ArgumentParser(description="快速 3D 体积分析")
    parser.add_argument('-i', '--input', required=True)
    parser.add_argument('-o', '--output', required=True)
    parser.add_argument('-e', '--eyeball', type=int, default=8)
    parser.add_argument('-w', '--workers', type=int, default=4)
    args = parser.parse_args()

    input_path, output_path = Path(args.input), Path(args.output)
    output_path.mkdir(parents=True, exist_ok=True)
    files = sorted(list(input_path.glob('*.nii*')))

    if not files:
        print(f"Error: No NIFTI files found in {args.input}")
        return

    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(process_single_file, f, DEFAULT_LABELS, args.eyeball): f for f in files}
        for future in tqdm(as_completed(futures), total=len(files), desc="3D 体积分析", unit="file"):
            results.append(future.result())

    report = {
        'generated_at': datetime.now().isoformat(),
        'analysis_type': '双侧体积分析（快速模式）',
        'summary': {'total': len(files), 'success': len([r for r in results if r['status'] == 'success'])},
        'file_results': results
    }

    report_path = output_path / 'volume_report_bilateral.json'
    with open(report_path, 'w', encoding='utf-8') as f:
        json.dump(report, f, indent=2)

    print(f"\n[完成] 分析完成，JSON 已保存至: {report_path}")


if __name__ == "__main__":
    main()