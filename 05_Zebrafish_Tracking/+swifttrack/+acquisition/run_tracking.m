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
    detection=swifttrack.acquisition.locate_target(frame,background,cfg.tracking);
    if detection.valid
        if k==1 || any(~isfinite(previousBody)) || sum((detection.body_xy-previousBody).^2)>cfg.tracking.update_distance_squared
            previousVoltage=swifttrack.acquisition.position_to_voltage(detection.target_xy,lookup,cfg);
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
