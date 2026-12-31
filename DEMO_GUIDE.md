# SWIFT demo guide

## Before you start

Download the [SWIFT code](https://github.com/Biooptics2021/SWIFT/archive/refs/heads/main.zip) and unzip it. Open the directory containing `swift_setup.m` in MATLAB. Run this command once per session.

```matlab
swift_setup
```

The examples were tested on Windows with MATLAB R2024b and Image Processing Toolbox. Surface fitting in **a** also uses Curve Fitting Toolbox. GPU reconstruction in **c** uses Parallel Computing Toolbox and a compatible GPU. Use `false` in the reconstruction calls to run on the CPU. The image volumes and four movies each require several GB of free memory during processing. Run one example at a time.

### Choose your data

The repository includes the inputs for bead alignment, PSF computation, both reconstruction algorithms, source volume rendering and the scattering model. Only the following examples need extra files.

| Example | Download | Check after extraction |
| --- | --- | --- |
| FOV8 depth and cortical traces | [View 0 and ROIs](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data/FOV8_view_0.zip), [view 11](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data/FOV8_view_11.zip), [view 12](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data/FOV8_view_12.zip), [view 13](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data/FOV8_view_13.zip) | All four movies and `Fall.mat` are in `data/FOV8/`. |
| Zebrafish tracking and registration | [Zebrafish](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data/SWIFT_zebrafish.zip) | `data/Fish/tracking.mat` and the three TIFF stacks are present. |
| Reconstruction from one RAW frame | [Camera frame and calibration](https://github.com/Biooptics2021/SWIFT/releases/download/demo-data/SWIFT_camera.zip) | `data/RL/image.9.raw` is next to `views.mat`. |

Extract the contents of each selected ZIP **into the directory containing `swift_setup.m`**. Merge the `data` folders. Do not put an extra folder named after the ZIP between the repository root and `data`.

### Input files

| Example | Files relative to the repository root |
| --- | --- |
| a | `data/PWA/bead_demo.mat`, `PWA.mat` and `scan_demo.mat` in the same folder |
| b | `data/psf_BFOV.mat` and `data/FOV8/` with `view_0.tif`, `view_11.mat`, `view_12.mat`, `view_13.mat` and `Fall.mat` |
| b, source volume | `data/Simulation/source.mat` |
| c | `data/PSF/measured_demo.mat`, `data/PSF/simulation_demo.mat`, `data/psf_BFOV.mat` and `data/RL/views.mat` |
| c, optional camera frame | `data/PWA/PWA.mat` plus `image.9.raw`, `calibration.mat`, `psf_group1.mat` and `psf_group2.mat` under `data/RL/` |
| d | `data/Fish/` with `tracking.mat`, `voltage_calibration.mat`, `landmarks.mat`, `atlas.mat` and `frame_7.tif`, `frame_17.tif`, `frame_27.tif` |
| e | The FOV8 inputs for the experimental comparison. The source volume inputs and `data/psf_BFOV.mat` for the optical model. |

## a. Generate and apply the PWA alignment map

```matlab
a = demo_PWA;
imagesc(a.maps.x(:,:,2) - a.maps.x(:,:,1))
axis image
colorbar
```

The bead stack contains seven segmented views of one field. The first view is the reference. The calibration thresholds the bead images at 50, keeps reference components with areas strictly between 5 and 100 pixels and finds the nearest centroid in each 31 × 31 search window. Each of the six remaining views has separate displacement surfaces for Y and X. The fit uses a first-order polynomial with bisquare weights.

The maps store **source coordinates in pixels** for inverse resampling. The Y displacement is evaluated first. The X model uses the updated Y coordinate. The reference view stays unchanged. The other six views are sampled with cubic interpolation. Run `demo_PWA` without an output to see the before and after overlays.

Inspect `a.matches{1}`, `a.quality`, `a.maps` and `a.corrected`. The reference example yields 84, 67, 73, 101, 101 and 101 matched beads in views 2–7. The residuals are measured on the calibration beads. The program saves the fit, maps and corrected images in `results/PWA/bead_calibration.mat`.

To apply the archived nine-field calibration to a segmented 1,339 × 1,331 × 7 stack, use `apply_pwa(images,fov)` with a field index from 1 to 9. This calibration is independent of the single-field bead example. `run_scan_demo` separately refits the global displacement against the scan voltages and evaluates the archived global and local surfaces at the example voltage. In R2024b one optional local bisquare fit reached the iteration limit. Its 36-point RMS residual was 0.0457 pixels. The fit diagnostics are retained in `maps.quality{3,2}` of the returned scan result.

## b. Estimate neuronal depth

```matlab
r = demo_DVE;
scatter3(r.position(:,1),r.position(:,2),r.depth_um,10,r.depth_um,'filled')
xlabel('X (pixels)')
ylabel('Y (pixels)')
zlabel('Group 1 depth (um)')
```

The FOV8 crop contains 1,070 simultaneous frames at 10 Hz in views 0, 11, 12 and 13. Each movie spans 256 × 256 detector samples on a 512 × 512 analysis grid. `Fall.mat` provides the Suite2p footprints, probability scores, fluorescence traces and cropped intensity corrections. The reference view is the same TIFF used for Suite2p. The supplied data allow the entire depth search to run in MATLAB.

The pipeline selects the second column of `iscell` above 0.15, then checks connected area, shape and mean fluorescence. For each candidate, it refines the central mask using pixel intensity at peak activity and temporal correlation with the original F trace. Side masks shift according to the FOV8 group 1 calibration. Each candidate depth from −250 to 250 µm in 2.5 µm steps is scored by summing the three Pearson correlations after four-sample moving averages. A complete footprint must fit inside each view. Unavailable samples are marked NaN. Tied maximum depths are averaged.

Check for 1,543 input ROIs, 415 above the probability threshold, 316 after shape selection and 315 with mean F at least 10. Of these, 310 have a valid three-view score, 303 reach 2 and 292 pass the final shape check. In this recording the archived binary flag marks 415 rows, whereas a fresh Suite2p 0.10.3 run marks 307. The 108 differing flags do not enter this selection. The ROI pixels, F, Fneu and probabilities match in both runs. These counts describe this crop. The search coordinate is relative to the focal group. It does not measure absolute depth below the cortex surface.

`results/FOV8/DVE.mat` contains the one-based Suite2p rows in `roi_id_matlab`, zero-based mask coordinates in `masks_xy512`, depth in µm, each view's correlation curve, F and Fneu. The displayed ΔF/F uses the 20th percentile of F. The depth search uses F without neuropil subtraction.

### Optional Suite2p extraction

For a new extraction install Suite2p 0.10.3 in a separate Python environment. Place `input.npy` and `settings.npy` in `data/FOV8/`. Keep the supplied `Fall.mat` in place for its illumination maps.

```matlab
fallFile = run_suite2p(pythonExecutable);
r = demo_DVE(fallFile);
```

Set `pythonExecutable` to the full path of the environment's Python executable. The wrapper uses a temporary copy of the reader to process all 1,070 frames in one batch. It leaves the installed package unchanged. Outputs go to `results/FOV8/extraction/`.

### Render a source volume

```matlab
simulate_volume
```

This single call renders frame 10 at 0.45 s and writes `results/Simulation/volume_010.mat`. The 192 × 192 × 300 array is ordered Y, X, Z at 1 µm sampling. Use `[volume,t] = simulate_volume(100)` to return another frame without writing a file.

The input is a central crop of one fixed NAOMi realization. It contains a static neuropil volume, labeled source voxels, component intensities and 500 samples of soma and dendrite gains at 20 Hz. Each call weights the emitters by their frame-specific gains, sums overlapping contributions and adds neuropil before conversion to the original 16-bit scale. The crop includes partial somata along the edges. Frame 10 corresponds to rows and columns 405–596 in the original 1 mm field. This example renders an existing realization without generating a new anatomical population.

## c. Compute the PSF and reconstruct a volume

```matlab
c = demo_PSF;
imagesc(max(c.groups{1}.psf(:,:,:,2),[],3))
axis image
v = demo_RL(false);
figure
imagesc(max(v{1},[],3))
axis image
colormap gray
```

**Bead measurement.** The input has 149 planes and seven views. The two groups use planes 75–125 and 45–95, centered on planes 100 and 70 respectively. The stage step is 4 µm. Each cropped bead is background-subtracted, thresholded at three image standard deviations and restricted to the largest connected component within ten pixels of its centroid. The binary centroid is fitted as a function of depth. Each group produces a 99 × 101 × 51 × 4 array. Check `c.groups{1}.geometry` for the fitted coefficients and `c.groups{1}.quality.empty` for missing beads. Both groups should have zero missing bead images.

**Optical calculation.** `demo_PSF` also evaluates the objective field by Debye integration at −10, 0 and 10 µm on a small on-axis grid. A separate pupil-filtering example starts from the archived complex wave field, applies the two sets of pupil apertures and propagates each selected view to its intensity image. The example uses a 1,025 × 1,025 Fourier grid. For the original 6,603 × 6,603 sampling, use `process_psf(simulation_config(true))`. This needs more memory. Results are saved under `results/PSF/`. The objective-field calculation follows Prevedel et al., *Simultaneous whole-animal 3D-imaging of neuronal activity using light-field microscopy*.

**Measured-PSF reconstruction.** The reconstruction uses the original `psf_BFOV.mat` calibration, independently of the PSF examples above. The seven views in `views.mat` are frame 10 of the simulated camera sequence. The two focal groups use [1 2 3 4] and [1 5 6 7] from field 5. The original Richardson–Lucy update runs 15 iterations per group. Expect two nonnegative 771 × 771 × 51 volumes with maxima close to 8,237 and 5,121. Use `demo_accelerated(false)` for the optional extrapolated update. Pass `true` for GPU execution.

**Optional RAW example.** `rawVolumes = demo_RAW(false)` reads a single 5,120 × 4,000 camera frame, segments the seven views, applies the field 5 PWA and flat-field corrections, and runs ten iterations. This recording uses its own 41-plane calibrations. Keep them paired with this RAW frame.

## d. Replay tracking and register the freely swimming fish

```matlab
track = replay_tracking;
fish = demo_tracking;
plot(fish.frame_ids,fish.measured_fluorescence(1,:),'o-')
xlabel('Frame')
ylabel('Mean regional fluorescence')
```

**Tracking.** The example uses the first 100 infrared frames of a flow-channel recording. The session background was checked against the saved target positions and commands. It subtracts the measured background, thresholds the channel and identifies the main component. The original detector assumes the fish faces positive X. It uses the forward portion of the component and a 20-pixel offset along the body axis to locate the target. The target and mirror commands are held until squared centroid displacement exceeds 200 pixels². The voltage lookup uses Y, X order.

Compare `track.target_xy` and `track.voltage_yx` with the recorded commands via `track.error_px` and `track.error_V`. All 100 frames should be valid, with differences below 10⁻⁶ in their respective units. These checks verify replay of the control logic. Physical mirror settling and camera timing require instrument measurements. The hardware entry point `acquire` is disabled by default and is never called by the demos.

**Registration and fluorescence.** Frames 7, 17 and 27 are reconstructed volumes from the same recording. The workflow estimates orientation, checks for a 180° reversal by cross-correlation, translates the volume and uses the paired landmarks for a local weighted mean transform. The same XY transform is applied to each depth plane. View `fish.projection(:,:,1)` for the first registered projection. Check `[fish.alignment.valid]` for three true values. The region readout contains 194 rows and three columns. Each value is the sum of the weighted voxel samples divided by the number of sampled voxels. This three-frame example tests spatial processing and extraction.

## e. Mouse cortex and scattering

### Experimental cortex

```matlab
e = demo_cortex(r);
good = isfinite(e.roi_r) & isfinite(e.background_r);
median(e.roi_r(good))
median(e.background_r(good))
```

Use the FOV8 result from **b**. Calling `demo_cortex` alone loads `results/FOV8/DVE.mat` or runs DVE if that file is absent. The program reopens the movies. At the first sampled maximum of the joint score, it compares each projected mask with a surrounding annulus of radius 16–24 pixels. The mean mask and annulus signals receive the same four-sample averaging before correlation with the reference trace. Annuli that cross the crop boundary are omitted. `sample_z_um` reports the sampled maximum and `depth_um` retains DVE's average over ties.

The crop gives 732 valid ROI–view pairs from 264 of the 292 retained ROIs. Median correlations are about 0.941 in the masks and 0.834 in the annuli. The annulus can include neighboring activity. These descriptive correlations are conditional on DVE selection and cannot identify the physical origin of the background.

### Controlled scattering comparison

```matlab
s = demo_scattering(10);
disp(s.rms_contrast)
disp(s.interior_contrast)
```

Each row is one view. Columns compare the same source with the measured optical response alone, with depth attenuation, and with attenuation plus a diffuse halo. Source voxels are integrated over camera pixels (4.5/3.47 µm). Linear depth weights distribute light between the 4 µm PSF samples. The center view uses both measured intervals, counting the overlap once. Side views use only measured planes.

At depth *z* in µm the historical forward model uses transmission exp(−*z*/380) and redistributes a fraction 0.20[1 − exp(−*z*/180)] of the transmitted light with an 18 µm Gaussian standard deviation. The three projections share a source and PSF normalization. The comparison omits camera noise and additional path-dependent vessel attenuation. The tissue parameters are model assumptions.

RMS contrast is the spatial population standard deviation divided by the mean. For view 1, frame 10, the full-image values are 0.1167, 0.1266 and 0.1277. The finite crop also produces edge darkening. For comparison, the second output excludes a border equal to the Gaussian filter radius (28 detector pixels). The interior values are 0.0345, 0.0356 and 0.0333. Both measurements are reported because the effect of adding the halo depends on the region analyzed. A modeled contrast change alone does not establish neuronal detection accuracy in vivo.
