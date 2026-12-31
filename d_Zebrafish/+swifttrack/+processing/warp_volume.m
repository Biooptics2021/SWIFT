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
