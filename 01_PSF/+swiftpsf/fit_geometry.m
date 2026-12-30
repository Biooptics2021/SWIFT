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
