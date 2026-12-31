function result = process_psf(cfg)
% Generate an experimental PSF calibration or simulate optical PSFs.
result.mode=cfg.mode;
result.config=cfg;
switch cfg.mode
    case 'measured'
        variables=who('-file',cfg.input_file);
        requested=intersect(variables,{'bead_crops','background','stage_step_um'});
        s=load(cfg.input_file,requested{:});
        assert(isfield(s,'bead_crops') && isfield(s,'background'),'Missing bead crops or background.');
        if isfield(s,'stage_step_um')
            assert(abs(s.stage_step_um-cfg.stage_step_um)<1e-10,'Configured and recorded stage steps differ.');
        end
        assert(size(s.background,4)==size(s.bead_crops,5),'Supply matching background crops for every FOV.');
        result.groups=cell(1,numel(cfg.groups));
        for group=1:numel(cfg.groups)
            g=cfg.groups(group);
            assert(all(g.frame_indices>=1 & g.frame_indices<=size(s.bead_crops,3)), ...
                'Frame range exceeds the bead scan.');
            z_um=(g.frame_indices-g.zero_frame)*cfg.stage_step_um;
            item=struct('z_um',z_um,'view_ids',g.view_ids);
            for fov=1:size(s.bead_crops,5)
                crops=s.bead_crops(:,:,g.frame_indices,g.view_ids,fov);
                background=s.background(:,:,g.view_ids,fov);
                [psf,quality]=clean_beads(crops,background,cfg.cleaning);
                geometry=fit_geometry(psf,z_um,cfg.centroid_mode);
                geometry.view_ids=g.view_ids;
                item.psf(:,:,:,:,fov)=scale_psf(psf,cfg.normalization);
                item.geometry(fov)=geometry;
                item.quality(fov)=quality;
            end
            result.groups{group}=item;
        end
    case 'simulation'
        s=load(cfg.input_file,'wave','z_um','pupil_centers_rc','metadata');
        result.groups=cell(1,size(s.pupil_centers_rc,3));
        viewIds={[1 2 3 4],[1 5 6 7]};
        for group=1:numel(result.groups)
            item=struct('z_um',s.z_um,'view_ids',viewIds{group});
            for fov=1:size(s.pupil_centers_rc,4)
                psf=swiftpsf.simulate_views(s.wave,s.pupil_centers_rc(:,:,group,fov),cfg);
                item.psf(:,:,:,:,fov)=scale_psf(psf,cfg.normalization);
            end
            result.groups{group}=item;
        end
        result.field_metadata=s.metadata;
    case 'objective'
        result.wave=swiftpsf.objective_field(cfg);
        result.z_um=cfg.z_um;
    otherwise
        error('Unknown mode: %s',cfg.mode);
end
folder=fileparts(cfg.output_file);
if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
save(cfg.output_file,'result','-v7.3');
fprintf('Saved %s PSF output: %s\n',cfg.mode,cfg.output_file);
end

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

function geometry = fit_geometry(psf,z_um,mode)
%FIT_GEOMETRY Fit X(Z), Y(Z), and the archived Y(X) parameterization.
assert(numel(z_um)==size(psf,3) && all(isfinite(z_um)) && numel(unique(z_um))>1, ...
    'Supply a physical depth for every plane.');
assert(ismember(mode,{'binary','weighted'}),'Choose binary or weighted centroids.');
centers=nan(2,size(psf,3),size(psf,4));
for view=1:size(psf,4)
    for plane=1:size(psf,3)
        image=psf(:,:,plane,view);
        cc=bwconncomp(image>0,8);
        stats=regionprops(cc,image,'Area','Centroid','WeightedCentroid');
        if isempty(stats), continue; end
        [~,index]=max([stats.Area]);
        if strcmp(mode,'binary'), xy=stats(index).Centroid; else, xy=stats(index).WeightedCentroid; end
        centers(:,plane,view)=xy.';
    end
end
geometry.system='SWIFT';
geometry.xz=nan(2,size(psf,4)); geometry.yz=geometry.xz; geometry.xy=geometry.xz;
geometry.fit_rmse=nan(2,size(psf,4));
for view=1:size(psf,4)
    valid=all(isfinite(centers(:,:,view)),1);
    assert(nnz(valid)>=2,'Too few bead planes in view %d.',view);
    z=reshape(z_um(valid),1,[]);
    x=centers(1,valid,view); y=centers(2,valid,view);
    geometry.xz(:,view)=polyfit(z,x,1);
    geometry.yz(:,view)=polyfit(z,y,1);
    if max(x)-min(x)>eps(max(abs(x))), geometry.xy(:,view)=polyfit(x,y,1); end
    geometry.fit_rmse(:,view)=[sqrt(mean((x-polyval(geometry.xz(:,view),z)).^2)); ...
        sqrt(mean((y-polyval(geometry.yz(:,view),z)).^2))];
end
geometry.center_xy=[(size(psf,2)+1)/2,(size(psf,1)+1)/2];
geometry.view_ids=1:size(psf,4);
geometry.z_range=[min(z_um),max(z_um)];
geometry.depth_units='um';
geometry.measured_centroids=centers;
geometry.centroid_mode=mode;
end

function psf = scale_psf(psf,mode)
%NORMALIZE Preserve scale or normalize total energy jointly across views per depth.
switch mode
    case 'none'
    case 'joint_plane_sum'
        for plane=1:size(psf,3)
            total=sum(double(psf(:,:,plane,:)),'all');
            assert(total>0,'A depth plane has zero energy.');
            psf(:,:,plane,:)=psf(:,:,plane,:)/total;
        end
    otherwise
        error('Unknown normalization: %s',mode);
end
end
