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
    frame=swiftpwa.segment_views(image,cfg.view_origins,cfg.view_size);
    if fov==1, bead_views=zeros([size(frame),numel(rawFiles)],'like',frame); end
    bead_views(:,:,:,fov)=frame;
    clear cleanup;
end
save(outputFile,'bead_views','-v7.3');
end
