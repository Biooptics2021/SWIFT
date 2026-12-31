function cfg = fish_config()
% Set the orientation slices, crop and landmark transform for the demo fish.
cfg.alignment.projection_slices = 25:45;
cfg.alignment.orientation_std_factor = 0.3;
cfg.alignment.center_threshold = [2 2];
cfg.alignment.center_yx = [1000 1000];
cfg.alignment.canvas_size = [2000 2000];
cfg.alignment.output_y = 750:1250;
cfg.alignment.output_x = 1:2000;
cfg.alignment.output_z = 1:61;
cfg.registration.rotate_180 = true;
cfg.registration.crop_y = 4:499;
cfg.registration.crop_x = 600:1399;
cfg.registration.crop_z = 4:58;
cfg.registration.method = 'lwm';
cfg.registration.neighbors = 12;
end
