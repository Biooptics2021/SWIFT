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
