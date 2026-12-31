function result = run_scan_demo(voltage,model)
%RUN_SCAN_DEMO Refit measured global shifts and evaluate an archived scan model.
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'results','PWA');
output=fullfile(folder,'scan_calibration.mat');
s=load(fullfile(root,'data','PWA','scan_demo.mat'));
cfg=struct('surface_type','poly22','robust','Bisquare');
[result.global,result.quality]=swiftpwa.fit_global(s.voltage,s.displacements,cfg);
if nargin<2, model=s.scan_model; end
result.scan_model=model;
if nargin==0, voltage=[-0.276 0.458]; end
result.voltage=voltage;
result.maps=scan_maps(model,result.voltage,[1339 1331]);
if ~isfolder(folder), mkdir(folder); end
save(output,'result','-v7.3');
fprintf('Saved scan calibration: %s\n',output);
end

function maps = scan_maps(model,voltage,imageSize)
%SCAN_MAPS Combine global and local residual surfaces at a decoded scan position.
assert(numel(voltage)==2 && all(isfinite(voltage)),'Provide two finite calibration voltages.');
[x,y]=meshgrid(1:imageSize(2),1:imageSize(1));
affine=model.pixel_to_voltage;
vx=voltage(1)+affine(1,1)*x+affine(1,2)*y+affine(1,3);
vy=voltage(2)+affine(2,1)*x+affine(2,2)*y+affine(2,3);
maps.x=repmat(x,1,1,7); maps.y=repmat(y,1,1,7);
maps.quality=cell(6,2);
cfg=struct('surface_type',model.surface_type,'robust',model.robust);
for view=1:6
    for axis=1:2
        values=zeros(size(model.grid_xy,1),1);
        for point=1:numel(values)
            values(point)=swiftpwa.evaluate(model.residual{point,view,axis},voltage(1),voltage(2));
        end
        [local,maps.quality{view,axis}]=swiftpwa.fit_surface(model.grid_xy(:,1),model.grid_xy(:,2),values,cfg);
        delta=swiftpwa.evaluate(model.global{view,axis},vx,vy)+swiftpwa.evaluate(local,x,y);
        if axis==1, maps.y(:,:,view+1)=y+delta; else, maps.x(:,:,view+1)=x+delta; end
    end
end
maps.convention='simultaneous_global_plus_residual';
end
