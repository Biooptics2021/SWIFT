function model = fit_scan(globalPwa,localPwa,voltage,gridXY,pixelToVoltage,cfg)
%FIT_SCAN Separate measured local surfaces into global and subvolume residuals.
% localPwa: 6-by-2-by-F cells (dy,dx); voltage: F-by-2 decoded coordinates.
assert(size(localPwa,1)==6 && size(localPwa,2)==2 && ...
    size(voltage,1)==size(localPwa,3) && size(voltage,2)==2, ...
    'Local calibrations and voltage rows must correspond.');
assert(size(gridXY,2)==2 && all(isfinite(gridXY(:))) && ...
    isequal(size(pixelToVoltage),[2 3]) && all(isfinite(pixelToVoltage(:))), ...
    'Provide pixel sampling coordinates and a finite 2-by-3 affine transform.');
model.schema_version=1;
model.global=globalPwa;
model.grid_xy=gridXY;
model.pixel_to_voltage=pixelToVoltage;
model.surface_type=cfg.surface_type;
model.robust=cfg.robust;
model.voltage_convention='Decoded calibration coordinates';
model.residual=cell(size(gridXY,1),6,2);
offset=[gridXY,ones(size(gridXY,1),1)]*pixelToVoltage.';
for view=1:6
    for axis=1:2
        residual=zeros(size(voltage,1),size(gridXY,1));
        for fov=1:size(voltage,1)
            total=swiftpwa.evaluate(localPwa{view,axis,fov},gridXY(:,1),gridXY(:,2));
            globalValue=swiftpwa.evaluate(globalPwa{view,axis}, ...
                voltage(fov,1)+offset(:,1),voltage(fov,2)+offset(:,2));
            residual(fov,:)=total-globalValue;
        end
        for point=1:size(gridXY,1)
            model.residual{point,view,axis}=swiftpwa.fit_surface( ...
                voltage(:,1),voltage(:,2),residual(:,point),cfg);
        end
    end
end
end
