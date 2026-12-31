function recording = acquire(cfg)
%ACQUIRE Explicit hardware entry; fluorescence files are saved by camera software.
% Requires Image Acquisition/Data Acquisition toolboxes and installed device drivers.
arguments
    cfg (1,1) struct
end
assert(cfg.hardware.enabled,...
    'Set hardware.enabled=true only for a configured experimental setup.');
assert(isfinite(cfg.hardware.settle_s) && cfg.hardware.settle_s>=0, ...
    'Provide a measured settling delay for this setup.');
assert(isfolder(cfg.output_dir),'Create the acquisition output directory first.');
file=fullfile(cfg.output_dir,'acquisition.mat');
assert(~isfile(file),'Acquisition output already exists.');
background=swifttrack.io.load_variable(cfg.background_file,'background');
lookup=load(cfg.voltage_file,'V_fitnew005','V_fitnew057');
hardware=swifttrack.acquisition.initialize_hardware(cfg.hardware);
cleanup=onCleanup(@() swifttrack.acquisition.shutdown_hardware(hardware,cfg.hardware));
recording=swifttrack.acquisition.run_tracking(hardware,background,lookup,cfg);
save(file,'recording','-v7.3');
end
