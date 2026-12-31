function [aligned,info] = align_volume(volume,reference,cfg)
%ALIGN_VOLUME Preserve legacy orientation, 180-degree check and circular centering.
info = struct('frame_id',0,'angle_deg',NaN,'shift_yx',[NaN NaN],'valid',false);
aligned = zeros(numel(cfg.output_y),numel(cfg.output_x),numel(cfg.output_z),'uint16');
ref = max(reference,[],3);
orientation = largest_orientation(ref,cfg.orientation_std_factor);
if ~isfinite(orientation), return; end
template = imrotate(ref,-orientation,'bilinear','crop');
image = max(single(volume(:,:,cfg.projection_slices)),[],3);
orientation = largest_orientation(image,cfg.orientation_std_factor);
if ~isfinite(orientation), return; end
rotated = zeros([cfg.canvas_size,size(volume,3)],'single');
for z=1:size(volume,3)
    slice = imrotate(single(volume(:,:,z)),-orientation,'bilinear','crop');
    rotated(1:size(slice,1),1:size(slice,2),z) = slice;
end
image = max(rotated,[],3);
normal = normxcorr2(template,image);
flipped = normxcorr2(template,rot90(image,2));
flip180 = max(flipped(:))>max(normal(:));
if flip180, rotated=flip(flip(rotated,1),2); end
image = max(rotated,[],3);
threshold = cfg.center_threshold(1)*mean(image(:))+cfg.center_threshold(2)*std(image(:));
objects = regionprops(image>threshold,'Area','Centroid');
if isempty(objects), return; end
[~,idx] = max([objects.Area]);
xy = objects(idx).Centroid;
shift = round(cfg.center_yx-[xy(2),xy(1)]);
rotated = circshift(rotated,[shift 0]);
aligned = uint16(rotated(cfg.output_y,cfg.output_x,cfg.output_z));
info.angle_deg = -orientation+180*flip180;
info.shift_yx = shift;
info.valid = true;
end

function value = largest_orientation(image,factor)
image = single(image);
objects = regionprops(image>mean(image(:))+factor*std(image(:)),'Area','Orientation');
value = NaN;
if ~isempty(objects)
    [~,idx] = max([objects.Area]);
    value = objects(idx).Orientation;
end
end
