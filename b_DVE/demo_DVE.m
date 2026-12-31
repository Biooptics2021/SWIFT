function result = demo_DVE(fallFile)
% Estimate FOV8 group 1 depths from the four cropped movies and Suite2p ROIs.
% Pass a new Fall.mat to repeat the search with another extraction of this TIFF.
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'data','FOV8');
if ~isfile(fullfile(folder,'view_11.mat'))
    error('Extract the FOV8 release files into data/FOV8 before running demo_DVE.');
end
if nargin==0, fallFile=fullfile(folder,'Fall.mat'); end
s=load(fallFile,'stat','iscell','F','Fneu');
assert(size(s.F,2)==1070,'Use the 1070-frame FOV8 recording.');
[ids,masks]=select_rois(s);
psf=load(fullfile(root,'data','psf_BFOV.mat'),'coef_psf_xz1','coef_psf_xy1');
cal.xz=psf.coef_psf_xz1(:,:,8);
cal.xy=psf.coef_psf_xy1(:,:,8);
views=read_views(folder);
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
out=fullfile(root,'results','FOV8');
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
