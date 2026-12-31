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
    swifttrack.acquisition.shutdown_hardware(hardware,cfg);
    rethrow(exception);
end
end
