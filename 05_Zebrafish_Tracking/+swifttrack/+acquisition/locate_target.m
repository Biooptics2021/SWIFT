function detection = locate_target(image,background,cfg)
%LOCATE_TARGET Legacy flow-channel head estimator; assumes the head faces +X.
% XY coordinates are pixels. This detector is not a general free-heading tracker.
assert(cfg.heading_positive_x,'This detector requires a +X head-direction prior.');
frame=single(image)-single(background);
roi=false(size(frame));
roi(cfg.roi_rows,cfg.roi_columns)=true;
frame(~roi | frame<cfg.threshold)=0;
mask=frame>0;
if strcmp(cfg.centroid_mode,'weighted')
    objects=regionprops(mask,frame,'Area','WeightedCentroid','Orientation');
    field='WeightedCentroid';
else
    objects=regionprops(mask,'Area','Centroid','Orientation');
    field='Centroid';
end
detection=struct('valid',false,'body_xy',[NaN NaN],'target_xy',[NaN NaN],'orientation_deg',NaN);
if isempty(objects), return; end
[~,i]=max([objects.Area]);
body=objects(i).(field);
frame(:,1:round(body(1)))=0;
mask=frame>0;
if strcmp(cfg.centroid_mode,'weighted')
    heads=regionprops(mask,frame,'Area','WeightedCentroid');
else
    heads=regionprops(mask,'Area','Centroid');
end
if isempty(heads), return; end
[~,j]=max([heads.Area]);
head=heads(j).(field);
angle=objects(i).Orientation;
offset=cfg.head_offset_px*[cosd(angle),-sind(angle)];
detection.valid=true;
detection.body_xy=body;
detection.target_xy=head+offset;
detection.orientation_deg=angle;
end
