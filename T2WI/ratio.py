#!/usr/bin/env python3
import argparse
import json
import math
from datetime import datetime
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm
import nibabel as nib
import numpy as np
import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import ndimage
from skimage.draw import ellipse
from skimage.measure import label as sk_label
from skimage.measure import perimeter_crofton, regionprops

ENABLE_DEBUG_PLOT = False
LABEL_NAMES = {1: "Inferior_rectus", 2: "Medialis_rectus", 3: "Superior_rectus", 4: "Lateral_rectus", 6: "Lacrimal"}
ELLIPSE_FIT_ERROR_THRESHOLD = 0.20
SOLIDITY_THRESHOLD = 0.75
CIRCULARITY_THRESHOLD = 0.55
CENTROID_SHIFT_RADIUS_RATIO = 0.40
MIN_SHAPE_AREA = 5


class NumpyEncoder(json.JSONEncoder):
    def default(self, value):
        if isinstance(value, np.ndarray):
            return value.tolist()
        if np.isscalar(value) and hasattr(value, "item"):
            return value.item()
        return super().default(value)


def load_nifti(filepath: Path, swap_axes: bool = True) -> np.ndarray:
    nii = nib.load(str(filepath))
    data = nii.get_fdata()
    if swap_axes: data = np.swapaxes(data, 0, 1)
    return data


def get_ellipse(mask: np.ndarray, shrink_factor: float = 0.75) -> np.ndarray:
    # 给一块 mask 拟合椭圆并按 shrink_factor 内缩，得到一个"只取中心区"的采样 ROI，避开边缘部分容积效应带来的污染。
    h, w = mask.shape
    ellipse_mask = np.zeros((h, w), dtype=np.uint8)
    if not np.any(mask):
        return ellipse_mask
    mask_8u = (mask > 0).astype(np.uint8)
    contours, _ = cv2.findContours(mask_8u, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    if contours:
        cnt = max(contours, key=cv2.contourArea)
        if len(cnt) >= 5:
            try:
                center, axes, angle = cv2.fitEllipse(cnt)
                shrunk_axes = (axes[0] * shrink_factor, axes[1] * shrink_factor)
                cv2.ellipse(ellipse_mask, (center, shrunk_axes, angle), 255, -1)
            except cv2.error:
                pass
    return ellipse_mask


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


def save_debug_plot(img, seg, m_lbls, l_lbl, save_path, title, mid_x):
    if img is None or not np.any(img): return
    h, w = img.shape
    fig, axs = plt.subplots(1, 2, figsize=(16, 8), dpi=100)
    colors = {1: [1, 0, 0, 0.5], 2: [0, 1, 0, 0.5], 3: [0, 0, 1, 0.5], 4: [1, 1, 0, 0.5], 6: [0, 1, 1, 0.8]}

    for i in [0, 1]:
        axs[i].imshow(img, cmap='gray')
        overlay = np.zeros((h, w, 4), dtype=np.float32)

        for side in ['R', 'L']:
            x_range = slice(0, int(mid_x)) if side == 'R' else slice(int(mid_x), w)
            for lbl in m_lbls + [l_lbl]:
                m_full = np.zeros((h, w), dtype=bool)
                m_full[:, x_range] = (seg[:, x_range] == lbl)

                if np.any(m_full):
                    if i == 0:
                        overlay[m_full] = colors.get(lbl, [1, 1, 1, 0.5])
                    else:
                        e_mask = get_ellipse(m_full)
                        final_roi = np.logical_and(e_mask > 0, m_full)
                        if np.any(final_roi): overlay[final_roi] = [0, 1, 0, 0.7]

        axs[i].imshow(overlay)
        axs[i].axis('off')

    axs[0].set_title(f"{title} - Raw Masks")
    axs[1].set_title(f"{title} - Ellipse Sampling")
    plt.tight_layout()
    plt.savefig(save_path, bbox_inches='tight')
    plt.close()


def find_layers(data: np.ndarray, e_lbl: int, mid_x: float) -> dict:
    # 先用眼球与球后结构(肌肉/骨)的相对位置判断"往后"的方向，球后第三层进行信号采样。
    eye_mask = (data == e_lbl)
    rear_mask = np.isin(data, [1, 2, 3, 4, 9])
    H, W, D = data.shape
    side_layers = {}

    z_global_eye = ndimage.center_of_mass(eye_mask)[2] if np.any(eye_mask) else D // 2
    z_global_rear = ndimage.center_of_mass(rear_mask)[2] if np.any(rear_mask) else z_global_eye
    global_dir = 1 if z_global_rear > z_global_eye else -1

    for side in ['R', 'L']:
        x_range = slice(0, int(mid_x)) if side == 'R' else slice(int(mid_x), W)
        s_mask = eye_mask[:, x_range, :]
        if not np.any(s_mask):
            side_layers[side] = None
            continue

        pixels_per_layer = np.sum(s_mask, axis=(0, 1)).astype(np.int64)
        max_layer = int(np.argmax(pixels_per_layer))
        reference_centroid, reference_radius = component_centroid_and_radius(s_mask[:, :, max_layer])

        first_layer_behind = None
        search_range = range(max_layer + 1, D) if global_dir == 1 else range(max_layer - 1, -1, -1)
        for layer in search_range:
            if pixels_per_layer[layer] < (0.01 * pixels_per_layer.sum()):
                first_layer_behind = layer
                break

        if first_layer_behind is not None:
            last_eye_layer = first_layer_behind - global_dir
            if 0 <= last_eye_layer < D and is_bad_eyeball_last_layer(
                s_mask[:, :, last_eye_layer],
                reference_centroid,
                reference_radius,
            ):
                first_layer_behind = last_eye_layer

        target = (first_layer_behind if first_layer_behind is not None else max_layer + global_dir) + (2 * global_dir)
        side_layers[side] = int(max(0, min(target, D - 1)))

    if side_layers.get('L') is None: side_layers['L'] = side_layers.get('R')
    if side_layers.get('R') is None: side_layers['R'] = side_layers.get('L')
    return side_layers


def calc_ratios(img_data, seg_data, m_lbls, l_lbl, e_lbl, r_lbl, stem, debug_dir):
    H, W, D = img_data.shape
    mid_x = W // 2
    muscle_layers = find_layers(seg_data, e_lbl, mid_x)

    lac_layers = {}
    for side in ['R', 'L']:
        x_range = slice(None, mid_x) if side == 'R' else slice(mid_x, None)
        s_mask = (seg_data[:, x_range, :] == l_lbl)
        lac_layers[side] = int(np.argmax(np.sum(s_mask, axis=(0, 1)))) if np.any(s_mask) else None

    # 以脑白质信号中位数作为全局基准，后面各结构信号都除以它做归一化(nSI)
    ref_val = 1.0
    ref_z = muscle_layers.get('R') or muscle_layers.get('L')
    if ref_z is not None:
        mask = (seg_data[:, :, ref_z] == r_lbl)
        if np.any(mask):
            ref_val = float(np.mean(img_data[:, :, ref_z][mask]))

    results = {'metadata': {'global_ref': round(ref_val, 2)}, 'ref_L': {}, 'ref_R': {}}

    for ref_side in ['L', 'R']:
        m_z = muscle_layers.get(ref_side)
        if m_z is None: continue

        res_node = results[f'ref_{ref_side}']
        res_node.update({'muscle_layer': m_z, 'raw': {}, 'ratio': {}})

        if ENABLE_DEBUG_PLOT and debug_dir:
            save_debug_plot(img_data[:, :, m_z], seg_data[:, :, m_z], m_lbls, l_lbl,
                            debug_dir / f"{stem}_Ref{ref_side}_MuscleLayer.png", f"Ref-{ref_side} Muscle", mid_x)

        l_z_side = lac_layers.get(ref_side)
        if ENABLE_DEBUG_PLOT and debug_dir and l_z_side is not None and l_z_side != m_z:
            save_debug_plot(img_data[:, :, l_z_side], seg_data[:, :, l_z_side], m_lbls, l_lbl,
                            debug_dir / f"{stem}_Ref{ref_side}_LacrimalLayer.png", f"Ref-{ref_side} Lacrimal", mid_x)

        for d_side in ['R', 'L']:
            d_x = slice(0, int(mid_x)) if d_side == 'R' else slice(int(mid_x), W)
            for lbl in m_lbls:
                name = f"{LABEL_NAMES.get(lbl, lbl)}_{d_side}"
                mask = (seg_data[:, d_x, m_z] == lbl)
                if np.any(mask):
                    e_mask = get_ellipse(mask)
                    roi = np.logical_and(e_mask > 0, mask)
                    val = float(np.mean(img_data[:, d_x, m_z][roi if np.any(roi) else mask]))
                    res_node['raw'][name] = round(val, 2)
                    res_node['ratio'][name] = round(val / ref_val, 4)

        for d_side in ['R', 'L']:
            d_x = slice(0, int(mid_x)) if d_side == 'R' else slice(int(mid_x), W)
            l_z = lac_layers.get(d_side)
            if l_z is not None:
                mask = (seg_data[:, d_x, l_z] == l_lbl)
                if np.any(mask):
                    e_mask = get_ellipse(mask)
                    roi = np.logical_and(e_mask > 0, mask)
                    val = float(np.mean(img_data[:, d_x, l_z][roi if np.any(roi) else mask]))
                    res_node['raw'][f"Lacrimal_{d_side}"] = round(val, 2)
                    res_node['ratio'][f"Lacrimal_{d_side}"] = round(val / ref_val, 4)
    return results


def process_single_file(img_p, seg_p, stem, args, debug_dir):
    try:
        img_d, seg_d = load_nifti(img_p), load_nifti(seg_p).astype(np.int32)
        return {'filename': stem, 'status': 'success',
                'measurements': calc_ratios(img_d, seg_d, args.muscles, args.lacrimal, args.eyeball,
                                            args.reference, stem, debug_dir)}
    except Exception as e:
        return {'filename': stem, 'status': 'failed', 'message': str(e)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--image', required=True)
    parser.add_argument('-s', '--seg', required=True)
    parser.add_argument('-o', '--output')
    parser.add_argument('-m', '--muscles', type=int, nargs='+', default=[1, 2, 3, 4])
    parser.add_argument('-l', '--lacrimal', type=int, default=6)
    parser.add_argument('-e', '--eyeball', type=int, default=8)
    parser.add_argument('-r', '--reference', type=int, default=9)
    parser.add_argument('-w', '--workers', type=int, default=4)
    args = parser.parse_args()

    out_dir = Path(args.output) if args.output else Path(args.seg)
    out_dir.mkdir(parents=True, exist_ok=True)
    debug_dir = (out_dir / 'debug_plots') if ENABLE_DEBUG_PLOT else None
    if debug_dir: debug_dir.mkdir(exist_ok=True)

    img_files = {f.name.replace('_0000', '').split('.')[0]: f for f in Path(args.image).glob("*.nii*")}
    seg_files = {f.name.split('.')[0]: f for f in Path(args.seg).glob("*.nii*")}
    pairs = [(img_files[s], seg_files[s], s) for s in seg_files if s in img_files]
    final_results = []

    with ProcessPoolExecutor(max_workers=args.workers) as exe:
        tasks = {exe.submit(process_single_file, i, s, st, args, debug_dir): st for i, s, st in pairs}
        for f in tqdm(as_completed(tasks), total=len(tasks), desc="处理中"):
            final_results.append(f.result())

    with open(out_dir / 'ratio_report.json', 'w', encoding='utf-8') as f:
        json.dump(final_results, f, indent=2, ensure_ascii=False, cls=NumpyEncoder)


if __name__ == "__main__":
    main()
