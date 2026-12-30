function [psf,quality] = clean_beads(crops,background,cfg)
%CLEAN_BEADS Subtract background, threshold noise, and retain the largest bead.
assert(size(background,1)==size(crops,1) && size(background,2)==size(crops,2) && ...
    size(background,3)==size(crops,4), ...
    'Supply one background crop per view.');
psf=zeros(size(crops),'single');
quality.empty=false(size(crops,3),size(crops,4));
quality.threshold=zeros(size(quality.empty));
quality.centroids=nan(2,size(crops,3),size(crops,4));
[x,y]=meshgrid(1:size(crops,2),1:size(crops,1));
for view=1:size(crops,4)
    for plane=1:size(crops,3)
        image=max(single(crops(:,:,plane,view))-single(background(:,:,view)),0);
        threshold=cfg.sigma_threshold*std(double(image(:)));
        quality.threshold(plane,view)=threshold;
        image(image<threshold)=0;
        cc=bwconncomp(image~=0,8);
        stats=regionprops(cc,'Area','Centroid');
        if isempty(stats), quality.empty(plane,view)=true; continue; end
        [~,index]=max([stats.Area]);
        center=stats(index).Centroid;
        keep=false(size(image)); keep(cc.PixelIdxList{index})=true;
        keep=keep & (x-center(1)).^2+(y-center(2)).^2<=cfg.radius_pixels^2;
        image(~keep)=0;
        psf(:,:,plane,view)=image;
        quality.centroids(:,plane,view)=center.';
    end
end
end
