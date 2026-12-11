# Orbital MRI automatic measurement code

本目录是眼眶自动测量代码。仅限非商业科研、教学及论文复现使用，具体条款见 [LICENSE](https://github.com/ZhangYufei01/orbital-mri-measurement/blob/main/LICENSE)。这是附有限制的源码公开，不是 OSI 标准开源授权。

## 目录

| 目录 | 脚本 | 指标 |
| --- | --- | --- |
| T1WI | T1.py | 左右参考层的自动突眼度 |
| Dixon_in_phase_T2WI | T2.py、ratio.py | 长轴、短轴、横截面积及归一化信号强度 nSI |
| 3D_T2WI | 3D.py | 左右侧结构体素数及体积 |

## 环境与运行

建议单独创建 Python 3.10 环境，在本目录运行：

```text
python -m pip install -r requirements.txt
```

各模态的 README 提供命令和字段说明。命令中的 data 和 results 均为示例相对路径，需要替换为自己的目录。输入、输出使用不同目录。不要放入不相关的 NIfTI 文件。

requirements.txt 用于独立安装；TESTED_ENVIRONMENT.txt 记录本次本机测试环境，两者不是同一个环境锁文件。本次没有联网创建全新环境。脚本不需要 PyTorch、CUDA、nnU-Net 或 GPU。

## 输入约定和限制

- 输入为三维 .nii 或 .nii.gz；Mask 使用整数标签、背景为 0；
- 脚本可能以退出码 0 结束但包含 status=failed 的病例；须检查逐病例状态、缺失字段及 null，不能仅看程序是否退出。部分脚本在空目录或没有匹配文件时也会输出空结果。

## 复核

synthetic_smoke_test.py 只生成临时合成 NIfTI，不使用患者数据。运行：

```text
python synthetic_smoke_test.py
```

测试覆盖四个命令行入口、T1 距离、T2 面积/轴长字段及 nSI、3D 体积。合成测试不是临床有效性验证，也不证明适用于任意影像方向。SOURCE_SHA256.json 可用于核查四个脚本快照；本目录不应包含本地运行缓存或患者结果。
