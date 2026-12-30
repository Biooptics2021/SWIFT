function corrected = apply_pwa(images,fov)
% Correct seven segmented views with the original nine-field calibration.
root=fileparts(fileparts(mfilename('fullpath')));
load(fullfile(root,'data','PWA','PWA.mat'),'pwa','view_size');
assert(isequal(size(images),[view_size 7]),'PWA requires seven 1339 x 1331 views.');
maps=swiftpwa.make_maps(pwa(:,:,fov),view_size,'dy_dx_sequential');
corrected=swiftpwa.apply_maps(images,maps);
end
