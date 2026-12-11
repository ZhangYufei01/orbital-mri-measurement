#!/usr/bin/env python3
import argparse
import sys
import json
import math
import traceback
from datetime import datetime
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm
import nibabel as nib
import numpy as np
from scipy import ndimage
from skimage.draw import ellipse
from skimage.measure import label as sk_label
from skimage.measure import perimeter_crofton, regionprops


class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, np.generic):
            return obj.item()
        return super().default(obj)


LABEL_NAMES = {1: "Inferior_rectus", 2: "Medialis_rectus", 3: "Superior_rectus", 4: "Lateral_rectus", 6: "Lacrimal"}
MUSCLE_LABELS = [1, 2, 3, 4]
ELLIPSE_FIT_ERROR_THRESHOLD = 0.20
SOLIDITY_THRESHOLD = 0.75
CIRCULARITY_THRESHOLD = 0.55
CENTROID_SHIFT_RADIUS_RATIO = 0.40
MIN_SHAPE_AREA = 5


def load_nifti(filepath: Path):
    nii = nib.load(str(filepath))
    zooms = nii.header.get_zooms()
    data = nii.get_fdata()
    data = np.swapaxes(data, 0, 1)
    return data, (zooms[1], zooms[0], zooms[2])


def process_single_file(filepath: Path, eyeball_label: int, lacrimal_label: int) -> dict:
    try:
        data, resolution = load_nifti(filepath)
        results = analyze_file(data, eyeball_label, lacrimal_label, resolution)
        return {'filename': filepath.name, 'status': 'success', 'measurements': results}
    except Exception as e:
        print(f"\n[错误] {filepath.name} 处理失败: {str(e)}", file=sys.stderr)
        traceback.print_exc(file=sys.stderr)
        return {'filename': filepath.name, 'status': 'failed', 'message': str(e)}


def analyze_file(data, eyeball_label, lacrimal_label, resolution):
    H, W, D = data.shape
    max_layer = find_max_eyeball_layer(data, eyeball_label)
    if max_layer is None:
        raise ValueError("Eyeball not found")

    eye_regions = get_label_regions(data[:, :, max_layer], eyeball_label)
    mid_x = (eye_regions[0]['centroid'][1] + eye_regions[1]['centroid'][1]) / 2 if len(eye_regions) >= 2 else W / 2

    muscle_ref_layers = find_side_specific_layers(data, eyeball_label, mid_x)

    lac_ref_layers = {'L': None, 'R': None}
    for side in ['R', 'L']:
        max_a, max_z = 0, None
        for z in range(D):
            regs = get_label_regions(data[:, :, z], lacrimal_label)
            if side == 'R':
                area = sum([r['area'] for r in regs if r['centroid'][1] < mid_x])
            else:
                area = sum([r['area'] for r in regs if r['centroid'][1] >= mid_x])

            if area > max_a:
                max_a, max_z = area, z
        lac_ref_layers[side] = max_z

    final_output = {
        'reference_mid_x': round(float(mid_x), 2),
        'ref_L': {}, 'ref_R': {}
    }

    for side_ref in ['L', 'R']:
        m_z = muscle_ref_layers.get(side_ref)
        l_z = lac_ref_layers.get(side_ref)

        final_output[f'ref_{side_ref}'] = {
            "muscle_layer": m_z,
            "lac_layer": l_z,
            "raw": {}
        }

        if m_z is not None:
            m_metrics = extract_raw_metrics_on_z(data, m_z, mid_x, resolution, mode='muscle')
            final_output[f'ref_{side_ref}']['raw'].update(m_metrics)

        if l_z is not None:
            l_metrics = extract_raw_metrics_on_z(data, l_z, mid_x, resolution, mode='lacrimal', lac_lbl=lacrimal_label)
            final_output[f'ref_{side_ref}']['raw'].update(l_metrics)

    return final_output


def extract_raw_metrics_on_z(data, z, mid_x, resolution, mode='muscle', lac_lbl=6):
    res_h, res_w, _ = resolution
    pixel_area_mm2 = res_h * res_w
    slice_data = data[:, :, z]
    results = {}

    if mode == 'muscle':
        for lbl in MUSCLE_LABELS:
            name = LABEL_NAMES[lbl]
            regions = get_label_regions(slice_data, lbl)

            for side in ['R', 'L']:
                if side == 'R':
                    side_regs = [r for r in regions if r['centroid'][1] < mid_x]
                else:
                    side_regs = [r for r in regions if r['centroid'][1] >= mid_x]

                if side_regs:
                    m = get_dual_metrics_bbox(side_regs[0]['pixels'], res_h, res_w)
                    if m:
                        results[f"{name}_{side}"] = {
                            "long_axis_px": m['long_axis_px'], "short_axis_px": m['short_axis_px'],
                            "long_axis_mm": m['long_axis_mm'], "short_axis_mm": m['short_axis_mm'],
                            "area_px": side_regs[0]['area'],
                            "area_mm2": round(float(side_regs[0]['area'] * pixel_area_mm2), 2),
                            "center": m['center_px']
                        }
    else:
        regions = get_label_regions(slice_data, lac_lbl)
        for side in ['R', 'L']:
            if side == 'R':
                side_pixels = [r['pixels'] for r in regions if r['centroid'][1] < mid_x]
            else:
                side_pixels = [r['pixels'] for r in regions if r['centroid'][1] >= mid_x]

            side_pixels_list = [p for p in side_pixels if len(p) > 0]

            if side_pixels_list:
                combined_pixels = np.concatenate(side_pixels_list, axis=0)
                m = get_dual_metrics_bbox(combined_pixels, res_h, res_w)
                if m:
                    results[f"Lacrimal_{side}"] = {
                        "long_axis_px": m['long_axis_px'], "short_axis_px": m['short_axis_px'],
                        "long_axis_mm": m['long_axis_mm'], "short_axis_mm": m['short_axis_mm'],
                        "area_px": m['area_px'],
                        "area_mm2": round(float(m['area_px'] * pixel_area_mm2), 2),
                        "center": m['center_px']
                    }
    return results


def get_label_regions(slice_2d, label):
    mask = (slice_2d == label).astype(np.uint8)
    labeled, n = ndimage.label(mask)
    regions = []
    for i in range(1, n + 1):
        comp = (labeled == i)
        centroid = ndimage.center_of_mass(comp)
        if not np.isnan(centroid[0]):
            regions.append({'centroid': centroid, 'pixels': np.argwhere(comp), 'area': int(np.sum(comp))})

    regions.sort(key=lambda r: r['area'], reverse=True)
    return regions


def get_dual_metrics_bbox(pixels: np.ndarray, res_h: float, res_w: float) -> dict | None:
    # 用 SVD 求点云主方向：第一主成分当长轴，第二主成分当短轴
    if len(pixels) < 5:
        return None
    pts_px = np.array([[p[1], p[0]] for p in pixels], dtype=np.float32)
    centroid_px = pts_px.mean(axis=0)
    centered_px = pts_px - centroid_px

    try:
        _, _, Vt_px = np.linalg.svd(centered_px, full_matrices=False)
    except Exception:
        return None

    v_long, v_short = Vt_px[0], Vt_px[1]
    proj_l_px = centered_px @ v_long
    long_px = float(proj_l_px.max() - proj_l_px.min())
    long_mm = long_px * np.linalg.norm(np.array([v_long[0] * res_w, v_long[1] * res_h])) / np.linalg.norm(v_long)

    step = 0.5
    scan_positions = np.arange(proj_l_px.min(), proj_l_px.max(), step)
    max_short_px = 0
    for pos in scan_positions:
        mask_slice = centered_px[np.abs(proj_l_px - pos) < (step / 1.5)]
        if len(mask_slice) >= 2:
            proj_s = mask_slice @ v_short
            thickness = proj_s.max() - proj_s.min()
            if thickness > max_short_px:
                max_short_px = thickness

    if max_short_px == 0:
        proj_s_all = centered_px @ v_short
        max_short_px = proj_s_all.max() - proj_s_all.min()

    short_mm = max_short_px * np.linalg.norm(np.array([v_short[0] * res_w, v_short[1] * res_h])) / np.linalg.norm(
        v_short)

    return {
        'center_px': [int(centroid_px[0]), int(centroid_px[1])],
        'long_axis_px': round(float(long_px), 2), 'short_axis_px': round(float(max_short_px), 2),
        'long_axis_mm': round(long_mm, 2), 'short_axis_mm': round(short_mm, 2),
        'area_px': len(pixels)
    }


def largest_component(mask: np.ndarray) -> np.ndarray:
    labeled = sk_label(mask.astype(bool), connectivity=2)
    if labeled.max() == 0:
        return np.zeros_like(mask, dtype=bool)
    counts = np.bincount(labeled.ravel())
    counts[0] = 0
    return labeled == int(np.argmax(counts))


def ellipse_fit_error(mask: np.ndarray) -> float:
    comp = largest_component(mask)
    area = int(comp.sum())
    if area < MIN_SHAPE_AREA:
        return float("nan")

    props = regionprops(sk_label(comp.astype(bool), connectivity=2))
    if not props:
        return float("nan")

    prop = max(props, key=lambda r: r.area)
    rr, cc = ellipse(
        prop.centroid[0],
        prop.centroid[1],
        prop.major_axis_length / 2,
        prop.minor_axis_length / 2,
        shape=mask.shape,
        rotation=prop.orientation,
    )
    ellipse_mask = np.zeros(mask.shape, dtype=bool)
    ellipse_mask[rr, cc] = True
    inter = int(np.logical_and(comp, ellipse_mask).sum())
    denom = int(comp.sum() + ellipse_mask.sum())
    if denom == 0:
        return float("nan")
    return 1.0 - (2.0 * inter / denom)


def component_centroid_and_radius(mask: np.ndarray) -> tuple[tuple[float, float] | None, float]:
    comp = largest_component(mask)
    area = int(comp.sum())
    if area < MIN_SHAPE_AREA:
        return None, float("nan")

    props = regionprops(sk_label(comp.astype(bool), connectivity=2))
    if not props:
        return None, float("nan")

    prop = max(props, key=lambda r: r.area)
    return (float(prop.centroid[0]), float(prop.centroid[1])), math.sqrt(float(area) / math.pi)


def is_bad_eyeball_last_layer(
    mask: np.ndarray,
    reference_centroid: tuple[float, float] | None = None,
    reference_radius: float | None = None,
) -> bool:
    comp = largest_component(mask)
    area = int(comp.sum())
    if area < MIN_SHAPE_AREA:
        return False

    props = regionprops(sk_label(comp.astype(bool), connectivity=2))
    if not props:
        return False

    prop = max(props, key=lambda r: r.area)
    perimeter = float(perimeter_crofton(comp, directions=4))
    circularity = 4.0 * math.pi * area / (perimeter * perimeter) if perimeter > 0 else float("nan")
    fit_error = ellipse_fit_error(comp)
    bad_shape = (
        (not math.isnan(fit_error) and fit_error > ELLIPSE_FIT_ERROR_THRESHOLD)
        or (not math.isnan(float(prop.solidity)) and float(prop.solidity) < SOLIDITY_THRESHOLD)
        or (not math.isnan(circularity) and circularity < CIRCULARITY_THRESHOLD)
    )

    if reference_centroid is not None and reference_radius is not None and not math.isnan(reference_radius):
        centroid_shift = math.dist((float(prop.centroid[0]), float(prop.centroid[1])), reference_centroid)
        bad_shape = bad_shape or (centroid_shift > CENTROID_SHIFT_RADIUS_RATIO * reference_radius)

    return bool(bad_shape)


def find_max_eyeball_layer(data: np.ndarray, eyeball_label: int) -> int | None:
    mask = (data == eyeball_label)
    pixels_per_layer = np.sum(mask, axis=(0, 1))
    if np.sum(pixels_per_layer) == 0:
        return None
    return int(np.argmax(pixels_per_layer))


def find_side_specific_layers(data: np.ndarray, eyeball_label: int, mid_x: float) -> dict:
    # 找球后第三层参考层
    eyeball_mask = (data == eyeball_label)
    muscle_mask = np.isin(data, MUSCLE_LABELS)
    H, W, D = data.shape
    if not np.any(eyeball_mask):
        return {'L': None, 'R': None}

    z_eye_avg = np.argwhere(eyeball_mask)[:, 2].mean()
    z_muscle_avg = np.argwhere(muscle_mask)[:, 2].mean() if np.any(muscle_mask) else z_eye_avg + 1
    direction = 1 if z_muscle_avg > z_eye_avg else -1

    side_layers = {}
    for side in ['R', 'L']:
        cond_slice = slice(0, int(mid_x)) if side == 'R' else slice(int(mid_x), W)
        side_mask = eyeball_mask[:, cond_slice, :]
        pixels_per_layer = np.sum(side_mask, axis=(0, 1))
        total_pixels = pixels_per_layer.sum()
        if total_pixels == 0:
            side_layers[side] = None
            continue

        max_layer = int(np.argmax(pixels_per_layer))
        reference_centroid, reference_radius = component_centroid_and_radius(side_mask[:, :, max_layer])
        threshold_current = 0.01 * total_pixels
        threshold_behind = 0.001 * total_pixels
        first_layer_behind = None
        search_range = range(max_layer + 1, D) if direction == 1 else range(max_layer - 1, -1, -1)

        for layer in search_range:
            current_pixels = pixels_per_layer[layer]
            rem_pixels = pixels_per_layer[layer + 1:].sum() if direction == 1 else pixels_per_layer[:layer].sum()
            if current_pixels < threshold_current and rem_pixels < threshold_behind:
                first_layer_behind = layer
                break

        if first_layer_behind is not None:
            last_eye_layer = first_layer_behind - direction
            if 0 <= last_eye_layer < D and is_bad_eyeball_last_layer(
                side_mask[:, :, last_eye_layer],
                reference_centroid,
                reference_radius,
            ):
                first_layer_behind = last_eye_layer

        final_layer = (first_layer_behind if first_layer_behind is not None else max_layer) + (2 * direction)
        side_layers[side] = int(max(0, min(final_layer, D - 1)))
    return side_layers


def main():
    parser = argparse.ArgumentParser(description="T2 多参考分析")
    parser.add_argument('-i', '--input', required=True)
    parser.add_argument('-o', '--output', required=True)
    parser.add_argument('-w', '--workers', type=int, default=4)
    parser.add_argument('-e', '--eyeball', type=int, default=8)
    parser.add_argument('-l', '--lacrimal', type=int, default=6)
    args = parser.parse_args()

    input_path, output_path = Path(args.input), Path(args.output)
    output_path.mkdir(parents=True, exist_ok=True)
    files = sorted(list(input_path.glob('*.nii*')))

    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(process_single_file, f, args.eyeball, args.lacrimal): f for f in files}
        for future in tqdm(as_completed(futures), total=len(files), desc="分析 T2WI 指标"):
            results.append(future.result())

    report = {'generated_at': datetime.now().isoformat(), 'results': results}
    with open(output_path / 'T2_analysis_report.json', 'w', encoding='utf-8') as f:
        json.dump(report, f, indent=2, cls=NumpyEncoder)


if __name__ == "__main__":
    main()
