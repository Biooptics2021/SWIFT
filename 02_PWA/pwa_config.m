function cfg = pwa_config()
%PWA_CONFIG Settings for already segmented SWIFT bead images.
root=fileparts(fileparts(mfilename('fullpath')));
cfg.input_file=fullfile(root,'data','PWA','bead_demo.mat');
cfg.output_file=fullfile(root,'results','PWA','bead_calibration.mat');
cfg.threshold=50;
cfg.reference_area=[5 100];
cfg.match_radius=15;
cfg.excluded_reference_xy=zeros(0,2);
cfg.surface_type='poly11';
cfg.robust='Bisquare';
cfg.warp_convention='dy_dx_sequential';
cfg.save_maps=false;
cfg.save_corrected=true;
end
