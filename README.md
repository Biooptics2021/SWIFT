# SWIFT

*Target-adaptive, high-speed, mesoscale volumetric imaging of biodynamics in vivo with scanning wide-field tomography*

Jiazhen Zhai<sup>†</sup>, Xicheng Ma<sup>†</sup>, Xinyue Chen, Yixin Chen, Weisheng Zhang, Junhao Deng, Hao Tang, Chi Liu, Junhao Liang, Jingyi Xu, Chenshuang Zhang, Liangcai Cao, Peifu Tang, Yu Mu, Licheng Zhang, Junle Qu<sup>*</sup> and Lingjie Kong<sup>*</sup>

<sup>†</sup> These authors contributed equally.<br>
<sup>*</sup> Correspondence to Junle Qu (jlqu@szu.edu.cn) or Lingjie Kong (konglj@tsinghua.edu.cn, lead contact).

## MATLAB examples

Open the repository folder in MATLAB and run `swift_setup`. The calibration and basic reconstruction examples are included. For FOV8, zebrafish or camera RAW data, download the corresponding [demo archives](https://github.com/Biooptics2021/SWIFT/releases/tag/demo-data) and extract them into the repository folder. The [demo guide](DEMO_GUIDE.md) lists the commands and expected results.

| Folder | Example | Entry point |
| --- | --- | --- |
| [a_PWA](a_PWA) | Generate and apply alignment maps from bead images | `demo_PWA` |
| [b_DVE](b_DVE) | Estimate neuronal depths from four synchronized views | `demo_DVE` |
| [c_PSF](c_PSF) | Compute point spread functions and reconstruct a volume | `demo_PSF`, `demo_RL(false)` |
| [d_Zebrafish](d_Zebrafish) | Replay tracking, register volumes and extract regional fluorescence | `replay_tracking`, `demo_tracking` |
| [e_Mouse_cortex](e_Mouse_cortex) | Compare cortical ROI and background signals and examine scattering | `demo_cortex`, `demo_scattering` |

Tested with MATLAB R2024b on Windows. The offline examples require no acquisition hardware.
