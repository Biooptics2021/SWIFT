function result = demo_tracking()
% Align frames 7, 17 and 27 and extract fluorescence from 194 atlas regions.
% Use replay_tracking for the separate infrared tracking example.
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'data','Fish');
cfg=fish_config();
points=load(fullfile(folder,'landmarks.mat'));
load(fullfile(folder,'atlas.mat'),'atlas');
transform=swifttrack.processing.fit_atlas_transform(points,cfg.registration);
ids=[7 17 27];
reference=swifttrack.io.read_volume(fullfile(folder,'frame_7.tif'));
signals=nan(numel(atlas.region_ids),numel(ids));
for k=1:numel(ids)
    file=fullfile(folder,sprintf('frame_%d.tif',ids(k)));
    volume=swifttrack.io.read_volume(file);
    [aligned,info]=swifttrack.processing.align_volume(volume,reference,cfg.alignment);
    info.frame_id=ids(k);
    result.alignment(k)=info;
    if info.valid
        warped=swifttrack.processing.warp_volume(aligned,transform,cfg.registration);
        result.projection(:,:,k)=max(warped,[],3);
        signals(:,k)=swifttrack.processing.extract_region_signals(warped,atlas);
    end
end
result.frame_ids=ids;
result.region_ids=atlas.region_ids;
result.measured_fluorescence=signals;
end
