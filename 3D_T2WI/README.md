# 3D T2WI

```text
python 3D_T2WI/3D.py -i data/3D_T2WI/masks -o results/3D_T2WI -w 1
```

输入为已有三维 Mask。默认标签：1 下直肌、2 内直肌、3 上直肌、4 外直肌、5 脂肪、6 泪腺、7 视神经、8 眼球。9 和 10 为旧版兼容名称；仅在输入实际包含时统计，未知正整数标签以 L 加编号命名，不代表模型必有这些类别。

眼球用于确定左右分界，可用 -e 修改其标签。**当前脚本不输出眼球自身的体积**：背景 0 和指定眼球标签被排除，其他正整数标签均按左右统计。

输出 volume_report_bilateral.json，file_results 为病例列表，label_stats 为各结构和眼别的数据：

- voxel_count：体素数。
- volume_mm3：体素数乘三轴间距的乘积，单位 mm3。
- volume_ml：volume_mm3 / 1000。
- side：R 或 L；方向假设见根目录 README。

附加字段沿用原脚本，不能视为已验证的通用几何输出：centroid_voxel 和 bounding_box 使用交换轴后的数组坐标；centroid_mm 只按间距缩放，不是含原点/方向的世界坐标，且沿用原间距次序，非等距数据需另行核查。largest_component_voxels 当前赋值为该侧总数，并非真正最大连通域数量。公开本快照时请以体素数及体积为主要指标。

测量算法未作修改；上述限制被明确保留，未为发布而悄悄改变既有结果。
