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
