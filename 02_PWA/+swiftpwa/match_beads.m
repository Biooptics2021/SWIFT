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
