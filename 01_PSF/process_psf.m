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
                [psf,quality]=swiftpsf.clean_beads(crops,background,cfg.cleaning);
                geometry=swiftpsf.fit_geometry(psf,z_um,cfg.centroid_mode);
                geometry.view_ids=g.view_ids;
                item.psf(:,:,:,:,fov)=swiftpsf.normalize(psf,cfg.normalization);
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
                item.psf(:,:,:,:,fov)=swiftpsf.normalize(psf,cfg.normalization);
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
