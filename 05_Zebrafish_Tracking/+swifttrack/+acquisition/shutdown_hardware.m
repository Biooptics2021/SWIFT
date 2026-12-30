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
