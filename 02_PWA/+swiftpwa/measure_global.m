function displacements = measure_global(images,referenceXY,cfg)
%MEASURE_GLOBAL Measure one calibration bead across views and scan positions.
% images: row-by-column-by-7-by-N; referenceXY: N-by-2 expected bead locations.
assert(size(images,3)==7 && isequal(size(referenceXY),[size(images,4),2]) && ...
    all(isfinite(referenceXY(:))), ...
    'Provide seven-view scan images and one expected reference XY per frame.');
displacements=nan(size(images,4),6,2);
for frame=1:size(images,4)
    binary=images(:,:,:,frame)>=cfg.threshold & images(:,:,:,frame)~=0;
    stats=regionprops(bwconncomp(binary(:,:,1),8),'Area','Centroid');
    if isempty(stats), continue; end
    keep=[stats.Area]>cfg.reference_area(1) & [stats.Area]<cfg.reference_area(2);
    centers=vertcat(stats(keep).Centroid);
    if isempty(centers), continue; end
    [~,index]=min(sum((centers-referenceXY(frame,:)).^2,2));
    position=centers(index,:);
    for view=2:7
        components=regionprops(bwconncomp(binary(:,:,view),8),'Centroid');
        if isempty(components), continue; end
        delta=vertcat(components.Centroid)-position;
        distance=sum(delta.^2,2);
        [best,index]=min(distance);
        if best<=cfg.match_radius^2
            displacements(frame,view-1,:)=reshape(delta(index,:),1,1,2);
        end
    end
end
end
