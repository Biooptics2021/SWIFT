function result = run_scan_demo()
%RUN_SCAN_DEMO Refit measured global shifts and evaluate an archived scan model.
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'results','PWA');
output=fullfile(folder,'scan_calibration.mat');
s=load(fullfile(root,'data','PWA','scan_demo.mat'));
cfg=struct('surface_type','poly22','robust','Bisquare');
[result.global,result.quality]=swiftpwa.fit_global(s.voltage,s.displacements,cfg);
result.scan_model=s.scan_model;
result.voltage=[-0.276 0.458];
result.maps=swiftpwa.scan_maps(s.scan_model,result.voltage,[1339 1331]);
if ~isfolder(folder), mkdir(folder); end
save(output,'result','-v7.3');
fprintf('Saved scan calibration: %s\n',output);
end
