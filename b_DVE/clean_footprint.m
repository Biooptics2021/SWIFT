function [mask,keep] = clean_footprint(local,cfg)
% Select the same component for measurement and editing. Pad a tight crop
% before morphology. A satellite must never enlarge the retained outline.
mask=false(size(local)); keep=false;
if ~any(local(:)), return; end
main=bwareafilt(logical(local),1,8);
if ~passes(main,cfg), return; end
r=cfg.closing_radius;
pad=r+2;
support=imfill(padarray(main,[pad pad],false),'holes');
one=strel('disk',1,0);
opened=imopen(support,one);
if ~any(opened(:)), return; end
core=bwareafilt(opened,1,8);
% A narrow spur may have split off. Do not reconstruct the detached lobe.
allowed=support & imdilate(core,one) & ~(opened & ~core);
if r>0
    core=imclose(core,strel('disk',r,0)) & allowed;
end
mask=core(pad+1:end-pad,pad+1:end-pad);
mask=mask & ~(local & ~main);
if ~any(mask(:)), return; end
mask=bwareafilt(mask,1,8);
keep=passes(mask,cfg);
end

function keep=passes(mask,cfg)
p=regionprops(mask,'Area','Perimeter','Solidity','MajorAxisLength','MinorAxisLength');
keep=isscalar(p) && p.Area>=cfg.area_range(1) && p.Area<=cfg.area_range(2) && ...
    4*pi*p.Area/max(p.Perimeter^2,eps)>=cfg.min_circularity && ...
    p.Solidity>=cfg.min_solidity && ...
    p.MajorAxisLength/max(p.MinorAxisLength,eps)<=cfg.max_axis_ratio;
end
