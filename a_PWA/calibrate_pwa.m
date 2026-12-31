function result = calibrate_pwa(cfg)
% Detect beads, fit displacement surfaces, and generate PWA correction.
s=load(cfg.input_file,'bead_views');
assert(size(s.bead_views,3)==7 && all(isfinite(s.bead_views(:))),'Expected seven finite, segmented views.');
result.view_size=[size(s.bead_views,1),size(s.bead_views,2)];
result.view_ids={[1 2 3 4],[1 5 6 7]};
result.pwa=cell(6,2,size(s.bead_views,4));
result.warp_convention=cfg.warp_convention;
result.config=cfg;
result.matches=cell(1,size(s.bead_views,4));
result.quality=cell(size(result.pwa));
for fov=1:size(s.bead_views,4)
    images=s.bead_views(:,:,:,fov);
    matches=swiftpwa.match_beads(images,cfg);
    [result.pwa(:,:,fov),result.quality(:,:,fov)]=swiftpwa.fit_views(matches,cfg);
    result.matches{fov}=matches;
    maps=swiftpwa.make_maps(result.pwa(:,:,fov),result.view_size,cfg.warp_convention);
    if cfg.save_maps, result.maps(fov)=maps; end
    if cfg.save_corrected
        result.corrected(:,:,:,fov)=swiftpwa.apply_maps(images,maps);
    end
end
folder=fileparts(cfg.output_file);
if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
save(cfg.output_file,'result','-v7.3');
fprintf('Saved PWA calibration: %s\n',cfg.output_file);
end
