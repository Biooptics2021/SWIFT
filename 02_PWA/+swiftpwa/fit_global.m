function [globalPwa,quality] = fit_global(voltage,displacements,cfg)
%FIT_GLOBAL Fit scan-dependent bead displacement in calibration voltage coordinates.
% voltage: N-by-2; displacements: N-by-6-by-2, with dx then dy.
assert(size(voltage,2)==2 && isequal(size(displacements),[size(voltage,1) 6 2]), ...
    'Expected N-by-2 voltage and N-by-6-by-2 displacements.');
globalPwa=cell(6,2); quality=cell(6,2);
for view=1:6
    for axis=1:2
        [globalPwa{view,axis},quality{view,axis}]=swiftpwa.fit_surface( ...
            voltage(:,1),voltage(:,2),displacements(:,view,3-axis),cfg);
    end
end
end
