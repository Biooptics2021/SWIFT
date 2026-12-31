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
    matches=match_beads(images,cfg);
    [result.pwa(:,:,fov),result.quality(:,:,fov)]=fit_views(matches,cfg);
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

function matches = match_beads(images,cfg)
%MATCH_BEADS Match local connected-component centroids to reference beads.
radius=cfg.match_radius;
binary=images>=cfg.threshold & images~=0;
stats=regionprops(bwconncomp(binary(:,:,1),8),'Area','Centroid');
area=[stats.Area].';
xy=round(vertcat(stats.Centroid));
keep=area>cfg.reference_area(1) & area<cfg.reference_area(2) & ...
    xy(:,1)>radius & xy(:,1)<=size(images,2)-radius & ...
    xy(:,2)>radius & xy(:,2)<=size(images,1)-radius;
xy=xy(keep,:);
xy=xy(~ismember(xy,cfg.excluded_reference_xy,'rows'),:);
assert(~isempty(xy),'No reference beads remain after filtering.');
matches.reference_xy=xy;
matches.displacement=nan(size(xy,1),6,2); % Last axis: dx, dy in pixels.
for view=2:7
    for bead=1:size(xy,1)
        x=xy(bead,1); y=xy(bead,2);
        patch=binary(y-radius:y+radius,x-radius:x+radius,view);
        components=regionprops(bwconncomp(patch,8),'Centroid');
        if isempty(components), continue; end
        centers=vertcat(components.Centroid);
        delta=centers-(radius+1);
        [~,nearest]=min(sum(delta.^2,2));
        matches.displacement(bead,view-1,:)=reshape(delta(nearest,:),1,1,2);
    end
end
end

function [pwa,quality] = fit_views(matches,cfg)
%FIT_VIEWS Fit dy and dx for each non-reference view.
pwa=cell(6,2); quality=cell(6,2);
for view=1:6
    valid=all(isfinite(matches.displacement(:,view,:)),3);
    xy=matches.reference_xy(valid,:);
    for axis=1:2
        values=matches.displacement(valid,view,3-axis);
        [pwa{view,axis},quality{view,axis}]=swiftpwa.fit_surface(xy(:,1),xy(:,2),values,cfg);
    end
end
end
