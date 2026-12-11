"""Run the unmodified measurement CLIs on temporary synthetic data only."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import nibabel as nib
import numpy as np


ROOT = Path(__file__).resolve().parent


def save_volume(folder, data):
    folder.mkdir(parents=True, exist_ok=True)
    # Fixtures use the internal (row, column, slice) layout of these scripts.
    path = folder / 'synthetic.nii.gz'
    nib.save(nib.Nifti1Image(np.swapaxes(data, 0, 1),
                           np.diag([0.5, 0.5, 2.0, 1.0])), path)
    return path


def run(relative, *args):
    env = dict(os.environ, PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1')
    result = subprocess.run([sys.executable, str(ROOT / relative), *map(str, args)],
                            cwd=ROOT, env=env, capture_output=True,
                            text=True, encoding='utf-8', errors='replace', timeout=120)
    if result.returncode:
        raise AssertionError(result.stdout + result.stderr)
    print('PASS CLI:', relative)


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def main():
    manifest = read(ROOT / 'SOURCE_SHA256.json')
    for entry in manifest['files']:
        digest = hashlib.sha256((ROOT / entry['file']).read_bytes()).hexdigest()
        assert digest == entry['sha256'], entry['file']
    with tempfile.TemporaryDirectory(prefix='orbital_measurement_synthetic_') as temp:
        base = Path(temp)
        t1 = np.zeros((64, 64, 12), dtype=np.uint8)
        t1[10:21, 10:21, 3] = 8
        t1[10:21, 42:53, 3] = 8
        t1[30:33, 5:9, 3] = 9
        t1[30:33, 55:59, 3] = 9
        save_volume(base / 't1', t1)
        run('T1WI/T1.py', '-i', base / 't1', '-o', base / 'out_t1', '-w', 1)
        row = read(base / 'out_t1/analysis_report.json')['results'][0]
        assert row['status'] == 'success', row
        for ref in ('ref_L', 'ref_R'):
            for side in ('L', 'R'):
                assert row['measurements'][ref][f'eye_{side}_analyzed_layer'] == 3
                assert row['measurements'][ref][f'eye_{side}_to_cheekline_distance_mm'] == 10.0

        seg = np.zeros_like(t1)
        yy, xx = np.ogrid[:64, :64]
        for cx in (16, 48):
            eye = ((yy - 18) ** 2 + (xx - cx) ** 2) <= 36
            for z in (2, 3, 4):
                seg[:, :, z][eye] = 8
            for label, y in ((1, 8), (2, 18), (3, 28), (4, 38)):
                seg[y:y + 6, cx - 3:cx + 4, 5:] = label
            seg[48:54, cx - 3:cx + 4, 5:] = 6
        seg[56:62, 24:40, 5:] = 9
        save_volume(base / 'seg', seg)
        img = np.full(seg.shape, 100, dtype=np.float32)
        img[seg == 9] = 50
        save_volume(base / 'img', img)
        run('Dixon_in_phase_T2WI/T2.py', '-i', base / 'seg',
            '-o', base / 'out_t2', '-w', 1)
        row = read(base / 'out_t2/T2_analysis_report.json')['results'][0]
        assert row['status'] == 'success', row
        for ref in ('ref_L', 'ref_R'):
            raw = row['measurements'][ref]['raw']
            assert len(raw) == 10, raw
            for metric in raw.values():
                assert metric['area_px'] == 42
                assert metric['area_mm2'] == 10.5
                assert metric['long_axis_mm'] == 3.0
                assert metric['short_axis_mm'] == 2.5
        run('Dixon_in_phase_T2WI/ratio.py', '-i', base / 'img', '-s', base / 'seg',
            '-o', base / 'out_ratio', '-w', 1)
        row = read(base / 'out_ratio/ratio_report.json')[0]
        assert row['status'] == 'success', row
        assert row['measurements']['metadata']['global_ref'] == 50
        for ref in ('ref_L', 'ref_R'):
            ratios = row['measurements'][ref]['ratio']
            assert len(ratios) == 10, ratios
            assert all(value == 2.0 for value in ratios.values())

        run('3D_T2WI/3D.py', '-i', base / 'seg', '-o', base / 'out_3d', '-w', 1)
        row = read(base / 'out_3d/volume_report_bilateral.json')['file_results'][0]
        assert row['status'] == 'success', row
        assert all(s['label_id'] != 8 for s in row['label_stats'])
        for stat in row['label_stats']:
            side = seg[:, :32, :] if stat['side'] == 'R' else seg[:, 32:, :]
            count = int(np.sum(side == stat['label_id']))
            assert stat['voxel_count'] == count
            assert stat['volume_mm3'] == count * 0.5
            assert stat['volume_ml'] == count * 0.5 / 1000
    print('PASS: source hashes, T1 distances, T2 axes/areas/nSI, 3D counts/volumes.')
    print('Synthetic tests only; no patient data or clinical validation.')


if __name__ == '__main__':
    main()
