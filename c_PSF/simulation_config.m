function cfg = simulation_config(fullSampling)
%SIMULATION_CONFIG Explicit geometry of the archived SWIFT pupil-filtering path.
if nargin<1, fullSampling=false; end
root=fileparts(fileparts(mfilename('fullpath')));
cfg.mode='simulation';
cfg.input_file=fullfile(root,'data','PSF','simulation_demo.mat');
cfg.output_file=fullfile(root,'results','PSF','simulated_psf.mat');
cfg.padded_size=[1025 1025];
if fullSampling, cfg.padded_size=[6603 6603]; end
cfg.reference_padded_size=[6603 6603];
cfg.pupil_radii=[440 sqrt(380000) sqrt(380000) sqrt(380000)];
cfg.crop_size=[303 297];
cfg.intermediate_size=[101 99];
cfg.transpose_output=true;
cfg.flip_rows=false;
cfg.output_size=[143 145];
cfg.intensity_scale=1e-24;
cfg.normalization='none';
end
