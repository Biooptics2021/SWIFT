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
background=load_variable(cfg.background_file,'background');
lookup=load(cfg.voltage_file,'V_fitnew005','V_fitnew057');
hardware=initialize_hardware(cfg.hardware);
cleanup=onCleanup(@() shutdown_hardware(hardware,cfg.hardware));
recording=run_tracking(hardware,background,lookup,cfg);
save(file,'recording','-v7.3');
end

function hardware = initialize_hardware(cfg)
%INITIALIZE_HARDWARE Configure the original camera adapter and NI output channels.
hardware=struct;
try
    hardware.laser=daq('ni');
    addoutput(hardware.laser,cfg.daq_device,cfg.laser_channel,'Digital');
    write(hardware.laser,0);
    hardware.trigger=daq('ni');
    addoutput(hardware.trigger,cfg.daq_device,cfg.camera_channel,'Digital');
    write(hardware.trigger,0);
    hardware.mirrors=daq('ni');
    addoutput(hardware.mirrors,cfg.daq_device,cfg.y_channel,'Voltage');
    addoutput(hardware.mirrors,cfg.daq_device,cfg.x_channel,'Voltage');
    hardware.video=videoinput(cfg.adapter,cfg.device_id,cfg.format);
    src=getselectedsource(hardware.video);
    src.Exposure=cfg.exposure;
    src.FrameRate=cfg.infrared_frame_rate;
    src.Gain=cfg.gain;
    triggerconfig(hardware.video,'manual');
    start(hardware.video);
catch exception
    shutdown_hardware(hardware,cfg);
    rethrow(exception);
end
end

function recording = run_tracking(hardware,background,lookup,cfg)
%RUN_TRACKING Software-timed loop; recorded times are not mirror position feedback.
frame=getsnapshot(hardware.video);
n=cfg.cycles;
recording.infrared=zeros([size(frame),n],'like',frame);
recording.position_xy=nan(2,n);
recording.voltage_yx=nan(2,n);
recording.loop_start_s=nan(1,n);
recording.trigger_on_s=nan(1,n);
recording.trigger_off_s=nan(1,n);
recording.valid=false(1,n);
recording.config=cfg;
recording.clock_note='Monotonic MATLAB software times, not measured device feedback.';
recording.fluorescence_note='External acquisition software must save fluorescence frames and trigger counts.';
previousBody=[NaN NaN];
previousTarget=[NaN NaN];
previousVoltage=cfg.hardware.neutral_yx;
timer=tic;
for k=1:n
    recording.loop_start_s(k)=toc(timer);
    recording.infrared(:,:,k)=frame;
    detection=locate_target(frame,background,cfg.tracking);
    if detection.valid
        if k==1 || any(~isfinite(previousBody)) || sum((detection.body_xy-previousBody).^2)>cfg.tracking.update_distance_squared
            previousVoltage=position_to_voltage(detection.target_xy,lookup,cfg);
            previousTarget=detection.target_xy;
            previousBody=detection.body_xy;
        end
        write(hardware.mirrors,previousVoltage);
        pause(cfg.hardware.settle_s);
    end
    frame=getsnapshot(hardware.video);
    if detection.valid
        write(hardware.laser,1);
        write(hardware.trigger,1);
        recording.trigger_on_s(k)=toc(timer);
        pause(cfg.hardware.trigger_hold_s);
        write(hardware.laser,0);
        write(hardware.trigger,0);
        recording.trigger_off_s(k)=toc(timer);
        recording.valid(k)=true;
    end
    recording.position_xy(:,k)=previousTarget';
    recording.voltage_yx(:,k)=previousVoltage';
    pause(cfg.hardware.cycle_pause_s);
end
end

function shutdown_hardware(hardware,cfg)
%SHUTDOWN_HARDWARE Release camera and return output channels to inactive states.
if isfield(hardware,'laser')
    try
        write(hardware.laser,0);
    catch
    end
end
if isfield(hardware,'trigger')
    try
        write(hardware.trigger,0);
    catch
    end
end
if isfield(hardware,'mirrors')
    try
        write(hardware.mirrors,cfg.neutral_yx);
    catch
    end
end
if isfield(hardware,'video')
    try
        stop(hardware.video);
    catch
    end
    try
        delete(hardware.video);
    catch
    end
end
end

function value = load_variable(filename, name)
%LOAD_VARIABLE Read one variable from a MAT file.
data = load(filename,name);
value = data.(name);
end
