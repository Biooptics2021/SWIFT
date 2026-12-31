function out = demo_cortex(r)
% Compare sub-VoV8 side-view mask traces with neighboring annuli at the DVE peak.
% With no input, load the saved result or run demo_DVE if it is missing.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'b_DVE'))
if nargin==0
    file=fullfile(root,'results','sub-VoV8','DVE.mat');
    if isfile(file), r=load(file); else, r=demo_DVE; end
end
p=load(fullfile(root,'data','psf_BFOV.mat'),'coef_psf_xz1','coef_psf_xy1');
xz=p.coef_psf_xz1(:,:,8); xy=p.coef_psf_xy1(:,:,8);
x=xz(1,:)'*r.z_grid_um+xz(2,:)';
y=xy(1,:)'.*x+xy(2,:)';
dx=x-x(1,:); dy=y-y(1,:);
views=read_views(fullfile(root,'data','sub-VoV8.mat'));
[xx,yy]=meshgrid(-24:24);
ann=xx.^2+yy.^2>=16^2 & xx.^2+yy.^2<=24^2;
ring=[yy(ann),xx(ann)];
n=numel(r.depth_um);
out.roi_id_matlab=r.roi_id_matlab;
out.depth_um=r.depth_um;
out.roi_r=nan(n,3);
out.background_r=nan(n,3);
out.roi_mean=nan(n,3);
out.background_mean=nan(n,3);
out.sample_z_um=nan(n,1);
for k=1:n
    f=movmean(double(r.F(k,:)),4);
    % For tied maxima, use the first sampled peak for the pixel readout.
    total=reshape(sum(r.per_view_r(k,:,:),2),1,[]);
    [~,j]=max(total,[],'omitnan');
    out.sample_z_um(k)=r.z_grid_um(j);
    for v=2:4
        points=r.masks_yx_dve{k}+[dy(v,j) dx(v,j)];
        roi=floor(points+.5);
        background=ring+floor(mean(points,1)+.5);
        if any(background(:)<0 | background(:)>=512), continue; end
        bg=background(:,1)+1+512*background(:,2);
        ix=roi(:,1)+1+512*roi(:,2);
        bg=setdiff(bg,ix);
        if isempty(bg), continue; end
        a=mean(views{v}(:,ix),2);
        b=mean(views{v}(:,bg),2);
        out.roi_mean(k,v-1)=mean(a);
        out.background_mean(k,v-1)=mean(b);
        cc=corrcoef(f,movmean(a,4)); out.roi_r(k,v-1)=cc(1,2);
        cc=corrcoef(f,movmean(b,4)); out.background_r(k,v-1)=cc(1,2);
    end
end
ok=isfinite(out.roi_r) & isfinite(out.background_r);
fprintf('%d paired ROI-view samples. Median r: mask %.3f, annulus %.3f.\n',...
    nnz(ok),median(out.roi_r(ok)),median(out.background_r(ok)))
if nargout==0
    figure
    plot(out.background_r(ok),out.roi_r(ok),'.'); hold on
    plot([-1 1],[-1 1],'k--'); axis equal; axis([-1 1 -1 1])
    xlabel('Annulus correlation'); ylabel('ROI correlation')
end
end
