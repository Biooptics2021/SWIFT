function r = replay_tracking()
% Replay 100 infrared frames and compare targets and voltages with logged commands.
% No hardware is opened. Positions are [X Y] pixels and outputs are [Y X] volts.
root=fileparts(fileparts(mfilename('fullpath')));
cfg=acquisition_config('','');
s=load(fullfile(root,'data','Fish','tracking.mat'));
lookup=load(cfg.voltage_file,'V_fitnew005','V_fitnew057');
n=size(s.frames,3);
r.target_xy=nan(n,2);
r.voltage_yx=nan(n,2);
r.valid=false(n,1);
held=[NaN NaN];
for k=1:n
    p=swifttrack.acquisition.locate_target(s.frames(:,:,k),s.background,cfg.tracking);
    if ~p.valid, continue; end
    if any(isnan(held)) || sum((p.body_xy-held).^2)>cfg.tracking.update_distance_squared
        held=p.body_xy;
        target=p.target_xy;
        voltage=swifttrack.acquisition.position_to_voltage(target,lookup,cfg);
    end
    r.target_xy(k,:)=target;
    r.voltage_yx(k,:)=voltage;
    r.valid(k)=true;
end
r.error_px=vecnorm(r.target_xy-s.target_xy,2,2);
r.error_V=vecnorm(r.voltage_yx-s.voltage_yx,2,2);
fprintf('Valid frames %d/%d. Max differences %.4g px and %.4g V.\n',...
    nnz(r.valid),n,max(r.error_px),max(r.error_V));
if nargout==0
    figure
    imagesc(s.frames(:,:,end)); axis image ij; colormap gray; hold on
    plot(r.target_xy(:,1),r.target_xy(:,2),'c.-')
end
end
