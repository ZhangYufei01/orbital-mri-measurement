#!/usr/bin/env python3
import argparse
import json
from datetime import datetime
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm
import nibabel as nib
import numpy as np
from scipy import ndimage


class NumpyEncoder(json.JSONEncoder):
    def default(self, o):
        if isinstance(o, np.generic):
            return o.item()
        return super().default(o)


def get_label_regions(slice_2d: np.ndarray, label: int, x_range: slice | None = None) -> list:
    # 取出某标签在该 2D 层上的所有连通域；x_range 用来只看左半或右半侧
    mask = (slice_2d == label).astype(np.uint8)
    if x_range is not None:
        new_mask = np.zeros_like(mask)
        new_mask[:, x_range] = mask[:, x_range]
        mask = new_mask

    labeled, n = ndimage.label(mask)
    regions = []
    for i in range(1, n + 1):
        comp = (labeled == i)
        centroid = ndimage.center_of_mass(comp)
        if not np.isnan(centroid[0]):
            regions.append({'centroid': centroid, 'p': comp})

    regions.sort(key=lambda r: np.sum(r['p']), reverse=True)
    return regions


def get_front_point(mask_2d: np.ndarray, front_unit_vector: np.ndarray, mid_point: np.ndarray) -> np.ndarray:
    # 沿"前方"法向量做投影，投影值最大的像素就是该结构最靠前的点
    coords = np.argwhere(mask_2d)
    coords_xy = np.column_stack((coords[:, 1], coords[:, 0]))
    projections = (coords_xy - mid_point) @ front_unit_vector
    return coords_xy[np.argmax(projections)]


def point_to_line_distance(point, line_p1, line_p2) -> float:
    p, a, b = np.array(point), np.array(line_p1), np.array(line_p2)
    line_vec = b - a
    line_len = np.linalg.norm(line_vec)
    if line_len == 0:
        return np.linalg.norm(p - a)
    proj_pt = a + np.dot(p - a, line_vec / line_len) * (line_vec / line_len)
    return np.linalg.norm(p - proj_pt)


def calculate_metrics_on_layer(slice_2d: np.ndarray, eyeball_label: int, cheekbone_label: int,
                               mid_x: int, zooms) -> dict | None:
    # 以两侧颧骨最前点连线为基准线，眼球最前点到该线的距离即突眼度。
    H, W = slice_2d.shape
    ranges = {'R': slice(0, mid_x), 'L': slice(mid_x, W)}
    results = {}

    eyes_all = get_label_regions(slice_2d, eyeball_label)
    cheeks_all = get_label_regions(slice_2d, cheekbone_label)

    if len(cheeks_all) < 2:
        return None

    if len(eyes_all) >= 2:
        c1, c2 = np.array(eyes_all[0]['centroid'][::-1]), np.array(eyes_all[1]['centroid'][::-1])
        mid_lee = (c1 + c2) / 2
        lee_vec = c2 - c1
    else:
        mid_lee = np.array([W / 2, H / 2])
        lee_vec = np.array([1, 0])

    lee_unit = lee_vec / (np.linalg.norm(lee_vec) + 1e-6)
    perp = np.array([-lee_unit[1], lee_unit[0]])
    front_unit = perp if perp[1] < 0 else -perp

    fc1 = get_front_point(cheeks_all[0]['p'], front_unit, mid_lee)
    fc2 = get_front_point(cheeks_all[1]['p'], front_unit, mid_lee)

    for side_key in ['L', 'R']:
        eye_this_side = get_label_regions(slice_2d, eyeball_label, ranges[side_key])
        if len(eye_this_side) > 0:
            fe = get_front_point(eye_this_side[0]['p'], front_unit, mid_lee)
            dist_px = point_to_line_distance(fe, fc1, fc2)
            results[side_key] = {
                'px': round(float(dist_px), 2),
                'mm': round(float(dist_px * zooms[0]), 3)
            }
        else:
            results[side_key] = {'px': None, 'mm': None}
    return results


def analyze_proptosis_dual_ref(filepath: Path, eyeball_label: int, cheekbone_label: int):
    # 左右眼各自找"眼球像素最多的那一层"作为本侧参考层，分别测量
    nii = nib.load(str(filepath))
    data = np.swapaxes(nii.get_fdata(), 0, 1)
    zooms = nii.header.get_zooms()
    H, W, D = data.shape
    mid_x = W // 2

    ref_layers = {'L': None, 'R': None}
    for side, x_range in [('R', slice(0, mid_x)), ('L', slice(mid_x, W))]:
        side_mask = (data[:, x_range, :] == eyeball_label)
        pixels_per_layer = np.sum(side_mask, axis=(0, 1))
        if pixels_per_layer.max() > 0:
            ref_layers[side] = int(np.argmax(pixels_per_layer))

    results = {}

    for ref_side in ['L', 'R']:
        target_layer = ref_layers[ref_side]
        key = f"ref_{ref_side}"

        if target_layer is not None:
            layer_metrics = calculate_metrics_on_layer(data[:, :, target_layer], eyeball_label, cheekbone_label, mid_x, zooms)
            if layer_metrics:
                results[key] = {
                    "eye_L_analyzed_layer": target_layer,
                    "eye_L_to_cheekline_distance_px": layer_metrics['L']['px'],
                    "eye_L_to_cheekline_distance_mm": layer_metrics['L']['mm'],
                    "eye_R_analyzed_layer": target_layer,
                    "eye_R_to_cheekline_distance_px": layer_metrics['R']['px'],
                    "eye_R_to_cheekline_distance_mm": layer_metrics['R']['mm']
                }
            else:
                results[key] = None
        else:
            results[key] = None

    return results, zooms


def wrapper(fp: Path, e: int, c: int) -> dict:
    try:
        measurements, zooms = analyze_proptosis_dual_ref(fp, e, c)
        return {
            'filename': fp.name, 'status': 'success', 'measurements': measurements,
            'spacing_mm': [round(zooms[0], 4), round(zooms[1], 4)]
        }
    except Exception as err:
        return {'filename': fp.name, 'status': 'failed', 'message': str(err)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', required=True)
    parser.add_argument('-o', '--output', required=True)
    parser.add_argument('-e', '--eyeball', type=int, default=8)
    parser.add_argument('-c', '--cheekbone', type=int, default=9)
    parser.add_argument('-w', '--workers', type=int, default=4)
    args = parser.parse_args()

    in_path = Path(args.input)
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    files = sorted(list(in_path.glob('*.nii*')))

    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(wrapper, f, args.eyeball, args.cheekbone): f for f in files}
        for future in tqdm(as_completed(futures), total=len(files), desc="T1 双参考分析"):
            results.append(future.result())

    report = {
        'generated_at': datetime.now().isoformat(),
        'results': results
    }
    with open(out_dir / "analysis_report.json", 'w', encoding='utf-8') as f:
        json.dump(report, f, indent=2, cls=NumpyEncoder)


if __name__ == "__main__":
    main()