# SWIFT

*Scanning wide-field tomography for high-speed, mesoscale-volumetric imaging of biodynamics in vivo*

Jiazhen Zhai, Xinyue Chen, Yixin Chen, Chi Liu, Junhao Deng, Hao Tang, Weisheng Zhang, Junhao Liang, Chenshuang Zhang, Liangcai Cao, Peifu Tang, Licheng Zhang, Yu Mu, Junle Qu, and Lingjie Kong

MATLAB code for SWIFT calibration, 3D reconstruction and neuronal depth estimation.

## Reconstruct a frame

The example data are separate. Place the seven views in `data/RL/views.mat` and the measured PSF in `data/psf_BFOV.mat`. Open the repository folder in MATLAB and run

```matlab
addpath('01_PSF','02_PWA','03_3D_Reconstruction', ...
        '04_Neuron_Extraction','05_Zebrafish_Tracking')
v = demo_RL(false);                % CPU, one volume per focal group
imagesc(max(v{1},[],3))
axis image off
colormap gray
```

The calibration scripts use `data/PSF/` (`measured_demo.mat`, `simulation_demo.mat`) and `data/PWA/` (`bead_demo.mat`, `scan_demo.mat`, `PWA.mat`).

## FOV8 depth estimation

DVE uses the same measured PSF. Place the following files in `data/FOV8/` and run the demo.

- `view_0.tif` and `Fall.mat` (Suite2p ROIs, traces and illumination maps)
- `view_11.mat`, `view_12.mat` and `view_13.mat` (side views)

```matlab
r = demo_DVE;
```

The four views share a 512 × 512 grid (256 × 256 native pixels, 1,070 frames at 10 Hz).
DVE uses the supplied Suite2p traces and skips depths where a shifted mask crosses the crop boundary.
The result is saved in `results/FOV8/DVE.mat`. Extracting new ROIs also requires Suite2p 0.10.3 and the `settings.npy` and `input.npy` files.

## Requirements

Tested on Windows with MATLAB R2024b and Image Processing Toolbox.
PWA fitting needs Curve Fitting Toolbox. GPU reconstruction needs Parallel Computing Toolbox.
The camera RAW and zebrafish examples require separate recordings.

The objective field calculation follows Prevedel et al., *Simultaneous whole-animal 3D-imaging of neuronal activity using light-field microscopy*.
