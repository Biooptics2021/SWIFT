# SWIFT

*Target-adaptive, high-speed, mesoscale volumetric imaging of biodynamics in vivo with scanning wide-field tomography*

Jiazhen Zhai<sup>†</sup>, Xicheng Ma<sup>†</sup>, Xinyue Chen, Yixin Chen, Weisheng Zhang, Junhao Deng, Hao Tang, Chi Liu, Junhao Liang, Jingyi Xu, Chenshuang Zhang, Liangcai Cao, Peifu Tang, Yu Mu, Licheng Zhang, Junle Qu<sup>*</sup> and Lingjie Kong<sup>*</sup>

<sup>†</sup> These authors contributed equally.<br>
<sup>*</sup> Correspondence to Junle Qu (jlqu@szu.edu.cn) or Lingjie Kong (konglj@tsinghua.edu.cn, lead contact).

## MATLAB examples

From the SWIFT folder, run `swift_setup` once in MATLAB. Start with `demo_PWA` to check the installation. See the [demo guide](DEMO_GUIDE.md) for inputs, steps and expected results.

| Example | Run | Extra data |
| --- | --- | --- |
| [a. View alignment](a_PWA) | `demo_PWA` or `run_scan_demo` | Included |
| [b. Depth localization](b_DVE) | `demo_DVE` | [sub-VoV8.mat](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data-v2/sub-VoV8.mat) |
| [c. Bead and optical PSFs](c_PSF) | `demo_PSF` | Included |
| [c. Reconstruction](c_PSF/Reconstruction) | `demo_RL(false)` or `demo_RAW(false)` | [Simulated views](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data-v2/SWIFT_simulation.zip) or [camera frame](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data-v2/SWIFT_camera.zip) |
| [d. Freely swimming zebrafish](d_Zebrafish) | `replay_tracking` and `demo_tracking` | [Zebrafish](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data-v2/SWIFT_zebrafish.zip) |
| [e. Mouse cortex](e_Mouse_cortex) | `demo_examples` or `demo_cortex` | Included examples or [sub-VoV8.mat](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data-v2/sub-VoV8.mat) |
| [e. Scattering](e_Mouse_cortex) | `demo_scattering` | [Simulation](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data-v2/SWIFT_simulation.zip) |

Save the MAT file directly in `data/`. Extract each ZIP in the SWIFT folder and merge the `data` folders. Tested on Windows with MATLAB R2024b. Offline examples require no acquisition hardware.
