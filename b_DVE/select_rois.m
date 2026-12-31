function [ids,masks] = select_rois(s)
% Select Suite2p rows by cell probability, footprint shape and mean fluorescence.
% Row IDs are one-based. Mask coordinates retain Suite2p's zero-based [Y X] order.
cfg.area_range=[70 800];
cfg.min_circularity=0.2;
cfg.min_solidity=0.2;
cfg.max_axis_ratio=2.5;
cfg.closing_radius=6;

ids=find(s.iscell(:,2)>0.15);
masks=cell(numel(ids),1);
for k=1:numel(ids)
    i=ids(k);
    if iscell(s.stat), roi=s.stat{i}; else, roi=s.stat(i); end
    y=double(roi.ypix(:)); x=double(roi.xpix(:));
    y0=min(y); x0=min(x);
    local=false(max(y)-y0+1,max(x)-x0+1);
    local(sub2ind(size(local),y-y0+1,x-x0+1))=true;
    [local,keep]=clean_footprint(local,cfg);
    if keep
        [y,x]=find(local);
        masks{k}=[y+y0-1,x+x0-1];   % Suite2p pixels are zero-based.
    end
end
good=~cellfun(@isempty,masks);
use=good & mean(double(s.F(ids,:)),2)>=10;
fprintf('Candidates: %d. Probability: %d. Shape: %d. Usable: %d.\n',...
    size(s.F,1),numel(ids),nnz(good),nnz(use));
ids=ids(use);
masks=masks(use);
end
