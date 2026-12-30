function prepare_measured(rawFiles,background,cfg,outputFile)
%PREPARE_MEASURED Crop an explicitly ordered RAW bead scan before processing.
% cfg: sensor_size, raw_type, crop_origins [view, row/column], crop_size.
assert(~isfile(outputFile),'Output exists: %s',outputFile);
assert(isequal(size(background),cfg.sensor_size),'Background must match the sensor.');
origins=cfg.crop_origins;
assert(size(origins,2)==2 && all(origins(:)>=1 & origins(:)==round(origins(:))) && ...
    all(origins(:,1)+cfg.crop_size(1)-1<=cfg.sensor_size(1)) && ...
    all(origins(:,2)+cfg.crop_size(2)-1<=cfg.sensor_size(2)), ...
    'Invalid one-based [row,column] crop origins.');
backgroundCrops=zeros([cfg.crop_size,size(origins,1)],'like',background);
for view=1:size(origins,1)
    rows=origins(view,1)+(0:cfg.crop_size(1)-1);
    cols=origins(view,2)+(0:cfg.crop_size(2)-1);
    backgroundCrops(:,:,view)=background(rows,cols);
end
for frame=1:numel(rawFiles)
    fid=fopen(rawFiles{frame},'rb');
    assert(fid~=-1,'Cannot open %s',rawFiles{frame});
    cleanup=onCleanup(@()fclose(fid));
    raw=fread(fid,prod(cfg.sensor_size),['*' cfg.raw_type]);
    assert(numel(raw)==prod(cfg.sensor_size) && isempty(fread(fid,1,'uint8')), ...
        'RAW size does not match one configured sensor frame.');
    image=reshape(raw,cfg.sensor_size);
    if frame==1
        bead_crops=zeros([cfg.crop_size,numel(rawFiles),size(origins,1)],'like',image);
    end
    for view=1:size(origins,1)
        rows=origins(view,1)+(0:cfg.crop_size(1)-1);
        cols=origins(view,2)+(0:cfg.crop_size(2)-1);
        bead_crops(:,:,frame,view)=image(rows,cols);
    end
    clear cleanup;
end
background=backgroundCrops;
save(outputFile,'bead_crops','background','-v7.3');
end
