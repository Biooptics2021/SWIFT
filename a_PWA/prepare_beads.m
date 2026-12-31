function prepare_beads(rawFiles,cfg,outputFile)
%PREPARE_BEADS Convert one explicitly ordered RAW image per FOV into bead_views.
% cfg: sensor_size [rows,columns], raw_type, view_origins [7,2], view_size.
assert(~isfile(outputFile),'Output exists: %s',outputFile);
for fov=1:numel(rawFiles)
    fid=fopen(rawFiles{fov},'rb');
    assert(fid~=-1,'Cannot open %s',rawFiles{fov});
    cleanup=onCleanup(@()fclose(fid));
    raw=fread(fid,prod(cfg.sensor_size),['*' cfg.raw_type]);
    assert(numel(raw)==prod(cfg.sensor_size) && isempty(fread(fid,1,'uint8')), ...
        'RAW size does not match one configured sensor frame.');
    image=reshape(raw,cfg.sensor_size);
    frame=segment_views(image,cfg.view_origins,cfg.view_size);
    if fov==1, bead_views=zeros([size(frame),numel(rawFiles)],'like',frame); end
    bead_views(:,:,:,fov)=frame;
    clear cleanup;
end
save(outputFile,'bead_views','-v7.3');
end

function views = segment_views(image,viewOrigins,viewSize)
%SEGMENT_VIEWS Crop seven views using calibrated [row,column] top-left origins.
assert(ismatrix(image) && isequal(size(viewOrigins),[7 2]) && ...
    all(viewOrigins(:)==round(viewOrigins(:))) && all(viewOrigins(:)>=1), ...
    'Supply a sensor image and seven integer crop origins.');
assert(all(viewOrigins(:,1)+viewSize(1)-1<=size(image,1)) && ...
    all(viewOrigins(:,2)+viewSize(2)-1<=size(image,2)), ...
    'Crop exceeds the sensor image.');
views=zeros([viewSize,7],'like',image);
for view=1:7
    rows=viewOrigins(view,1)+(0:viewSize(1)-1);
    columns=viewOrigins(view,2)+(0:viewSize(2)-1);
    views(:,:,view)=image(rows,columns);
end
end
