# Dixon in-phase T2WI

## 形态测量

```text
python Dixon_in_phase_T2WI/T2.py -i data/T2WI/masks -o results/T2WI -w 1
```

仅需 Mask。默认标签：1 下直肌、2 内直肌、3 上直肌、4 外直肌、6 泪腺、8 眼球；不要求脂肪标签。眼球和泪腺编号可用 -e、-l 修改，肌肉编号在脚本常量中定义。

输出 T2_analysis_report.json。measurements.ref_L/ref_R 分别采用左右眼对应的球后参考层，泪腺采用对应侧最大面积层。每个节点的 raw 包含两侧结构；例如 Inferior_rectus_R。各自参考时从 ref_L 取 _L 项，从 ref_R 取 _R 项。

结构字段包括 long_axis_mm、short_axis_mm、area_mm2，以及相应像素字段。横截面积直接由区域像素数乘层内像素面积得到，不由长短径估算。肌肉取该侧最大连通区域，泪腺合并该侧该层区域；不足 5 像素等无法生成形态指标的区域可能缺失。

## 信号强度

```text
python Dixon_in_phase_T2WI/ratio.py -i data/T2WI/images -s data/T2WI/masks -o results/T2WI -w 1
```

需要已配准到同一网格的原始 MRI 和 Mask。9 为脑白质参考标签，支持 -r 修改。图像 case001.nii.gz 或 case001_0000.nii.gz 对应 Mask case001.nii.gz。病例名不要包含额外的点号：原脚本按第一个点号截断匹配，不匹配的文件不会被处理。

输出 ratio_report.json，为病例列表；measurements 下 raw 是目标 ROI 平均信号，ratio 是目标信号除以 global_ref 的无量纲 nSI。实际代码使用参考 ROI 的均值，虽然原脚本的一处注释写了中位数。两侧共用一个参考信号，默认调试图输出关闭。

注意：原代码在参考标签缺失时使用 1.0 作为回退值，不能将这种结果当作可靠归一化指标；参考均值为零也不适合计算。须确保参考 ROI 存在且信号有效。形态和信号脚本的球后选层实现有所不同，分别以各自输出的 muscle_layer 为准，不要假定必定相同。

两个脚本独立运行；没有跨模态汇总或 Excel 输出。所有层索引从 0 开始，方向约定见根目录 README。
