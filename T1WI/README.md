# T1WI

```text
python T1WI/T1.py -i data/T1WI/masks -o results/T1WI -w 1
```

在仓库根目录运行。输入仅需 Mask，默认眼球标签 8、骨性参考标签 9、背景 0。可用 -e 和 -c 修改这两个标签编号。-w 为工作进程数，首次检查建议 1。

输出 analysis_report.json，results 为病例列表。每侧眼球像素最多的切片作为该侧参考层，面积并列时取最早索引。在每个参考层以双侧骨性参考结构前点连线计算两眼距离，分别存入 measurements.ref_L 和 ref_R。

- 各自参考时：左眼读取 ref_L.eye_L_to_cheekline_distance_mm，右眼读取 ref_R.eye_R_to_cheekline_distance_mm。
- 同一侧为基准时：在对应 ref_L 或 ref_R 下读取双眼结果。
- eye_L_analyzed_layer / eye_R_analyzed_layer 是从 0 开始的层索引。
- 距离字段以 _px 和 _mm 区分像素及毫米。缺少必要结构时可能为 null，即使病例 status 为 success 也需检查。

方向和各向同性层内间距要求见根目录 README。原算法将像素距离乘第一个轴的间距，不处理任意各向异性层内距离。此脚本不读取人工角膜顶点记录，也不会覆盖最终 Excel。
