function measured = demo_PSF(fullSampling)
% Calibrate two focal groups from the bead scan and return the measured PSFs.
% The objective field and simulated views are saved separately in results/PSF.
if nargin==0, fullSampling=false; end
measured=process_psf(measured_config());
process_psf(objective_config());
process_psf(simulation_config(fullSampling));
end

function cfg = measured_config()
%MEASURED_CONFIG Extract and fit two focal groups from the bead-scan example.
root=fileparts(fileparts(mfilename('fullpath')));
cfg.mode='measured';
cfg.input_file=fullfile(root,'data','PSF','measured_demo.mat');
cfg.output_file=fullfile(root,'results','PSF','measured_calibration.mat');
cfg.groups(1)=struct('view_ids',[1 2 3 4],'frame_indices',75:125,'zero_frame',100);
cfg.groups(2)=struct('view_ids',[1 5 6 7],'frame_indices',45:95,'zero_frame',70);
cfg.stage_step_um=4;
cfg.cleaning=struct('sigma_threshold',3,'radius_pixels',10);
cfg.centroid_mode='binary';
cfg.normalization='none';
end

function cfg = objective_config()
%OBJECTIVE_CONFIG Small on-axis Debye example with archived optical parameters.
root=fileparts(fileparts(mfilename('fullpath')));
s=load(fullfile(root,'data','PSF','simulation_demo.mat'),'objective');
o=s.objective;
cfg.mode='objective';
cfg.output_file=fullfile(root,'results','PSF','objective_field.mat');
cfg.magnification=o.M;
cfg.na=o.NA;
cfg.refractive_index=o.n;
cfg.wavelength_m=o.lambda;
cfg.objective_focal_length_m=o.fobj;
cfg.grid_size=[31 31];
cfg.sampling_m=o.pixelPitch/o.OSR;
cfg.z_um=[-10 0 10];
end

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
