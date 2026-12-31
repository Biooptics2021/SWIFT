function result = demo_tracking()
% Align frames 7, 17 and 27 and extract fluorescence from 194 atlas regions.
% Use replay_tracking for the separate infrared tracking example.
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'data','Fish');
cfg=fish_config();
points=load(fullfile(folder,'landmarks.mat'));
load(fullfile(folder,'atlas.mat'),'atlas');
transform=fit_atlas_transform(points,cfg.registration);
ids=[7 17 27];
reference=read_volume(fullfile(folder,'frame_7.tif'));
signals=nan(numel(atlas.region_ids),numel(ids));
for k=1:numel(ids)
    file=fullfile(folder,sprintf('frame_%d.tif',ids(k)));
    volume=read_volume(file);
    [aligned,info]=align_volume(volume,reference,cfg.alignment);
    info.frame_id=ids(k);
    result.alignment(k)=info;
    if info.valid
        warped=warp_volume(aligned,transform,cfg.registration);
        result.projection(:,:,k)=max(warped,[],3);
        signals(:,k)=extract_region_signals(warped,atlas);
    end
end
result.frame_ids=ids;
result.region_ids=atlas.region_ids;
result.measured_fluorescence=signals;
end

function cfg = fish_config()
% Set the orientation slices, crop and landmark transform for the demo fish.
cfg.alignment.projection_slices = 25:45;
cfg.alignment.orientation_std_factor = 0.3;
cfg.alignment.center_threshold = [2 2];
cfg.alignment.center_yx = [1000 1000];
cfg.alignment.canvas_size = [2000 2000];
cfg.alignment.output_y = 750:1250;
cfg.alignment.output_x = 1:2000;
cfg.alignment.output_z = 1:61;
cfg.registration.rotate_180 = true;
cfg.registration.crop_y = 4:499;
cfg.registration.crop_x = 600:1399;
cfg.registration.crop_z = 4:58;
cfg.registration.method = 'lwm';
cfg.registration.neighbors = 12;
end

function volume = read_volume(filename)
%READ_VOLUME Read a scalar, multipage TIFF as rows x columns x depth.
info = imfinfo(filename);
assert(~isempty(info),'Empty TIFF: %s',filename);
first = imread(filename,1,'Info',info);
assert(ismatrix(first),'Only grayscale TIFF is supported.');
volume = zeros(size(first,1),size(first,2),numel(info),'like',first);
volume(:,:,1) = first;
for z = 2:numel(info)
    volume(:,:,z) = imread(filename,z,'Info',info);
end
end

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

function transform = fit_atlas_transform(annotations,cfg)
%FIT_ATLAS_TRANSFORM Fit moving-to-standard XY points in cropped image coordinates.
points = annotations.landmarks;
assert(isequal(size(points.moving_xy),size(points.standard_xy)), ...
    'Moving and standard point lists must match.');
assert(size(points.moving_xy,1)>=cfg.neighbors,'Insufficient matched points.');
assert(all(isfinite(points.moving_xy(:))) && all(isfinite(points.standard_xy(:))), ...
    'Landmarks must be finite; exclude CSV headers during import.');
transform = fitgeotform2d(points.moving_xy,points.standard_xy,cfg.method,cfg.neighbors);
end

function warped = warp_volume(volume,transform,cfg)
%WARP_VOLUME Apply the same XY transform to each depth slice, without Z warping.
if cfg.rotate_180, volume=flip(flip(volume,1),2); end
volume = volume(cfg.crop_y,cfg.crop_x,cfg.crop_z);
warped = zeros(size(volume),'like',volume);
outputRef = imref2d([size(volume,1),size(volume,2)]);
for z=1:size(volume,3)
    warped(:,:,z) = imwarp(volume(:,:,z),transform,'OutputView',outputRef);
end
end

function values = extract_region_signals(volume,atlas)
%EXTRACT_REGION_SIGNALS Mean fluorescence with original atlas weights preserved.
% TIFF volume: Y x X x Z. Atlas indices: X x Y x Z, MATLAB column-major.
image = permute(single(volume),[2 1 3]);
assert(isequal(size(image),double(atlas.volume_size)), ...
    'Image and atlas spatial dimensions differ.');
n = numel(atlas.region_ids);
values = zeros(n,1);
for r=1:n
    indices = atlas.indices{r};
    if isempty(indices), continue; end
    samples = image(indices);
    if isfield(atlas,'weights')
        samples = samples.*single(atlas.weights{r});
    end
    values(r) = double(sum(samples,'native')) / numel(indices);
end
end
