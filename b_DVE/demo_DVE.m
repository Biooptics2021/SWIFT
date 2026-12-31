function result = demo_DVE(fallFile)
% Estimate sub-VoV8 group 1 depths from the four cropped movies and Suite2p ROIs.
% Pass a new Fall.mat to repeat the search with another extraction of this TIFF.
root=fileparts(fileparts(mfilename('fullpath')));
file=fullfile(root,'data','sub-VoV8.mat');
if ~isfile(file)
    error('Download sub-VoV8.mat from the SWIFT release and put it in data/.');
end
if nargin==0, fallFile=file; end
s=load(fallFile,'stat','iscell','F','Fneu');
assert(size(s.F,2)==1070,'Use the 1070-frame sub-VoV8 recording.');
[ids,masks]=select_rois(s);
psf=load(fullfile(root,'data','psf_BFOV.mat'),'coef_psf_xz1','coef_psf_xy1');
cal.xz=psf.coef_psf_xz1(:,:,8);
cal.xy=psf.coef_psf_xy1(:,:,8);
views=read_views(file);
result=estimate_depth(views,masks,s.F(ids,:),cal);
clear views
result.roi_id_matlab=ids(result.keep);
result.candidate_ids=ids;
result.F=s.F(result.roi_id_matlab,:);
result.Fneu=s.Fneu(result.roi_id_matlab,:);
centers=cellfun(@(xy)mean(xy,1),result.masks_xy512,'UniformOutput',false);
result.position=[vertcat(centers{:}),result.depth_um];
% Display traces only. The depth search uses the original F.
F0=prctile(result.F,20,2);
result.dFF=(result.F-F0)./F0;
result.time_s=(0:size(s.F,2)-1)/10;
out=fullfile(root,'results','sub-VoV8');
if ~isfolder(out), mkdir(out); end
save(fullfile(out,'DVE.mat'),'-struct','result');
fprintf('Score >= 2: %d. Final ROIs: %d.\n',nnz(result.all_scores>=2),nnz(result.keep));
if nargout==0
    p=result.position;
    figure
    subplot(1,2,1); scatter(p(:,1),p(:,2),14,p(:,3),'filled')
    axis image ij; xlim([0 512]); ylim([0 512]); colorbar
    title('Depth (\mum)')
    subplot(1,2,2); imagesc(result.time_s,1:size(p,1),result.dFF)
    xlabel('Time (s)'); ylabel('ROI'); title('\DeltaF/F'); colorbar
end
end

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
