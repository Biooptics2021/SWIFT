function images = segment_views(raw,calibration,viewIds)
%SEGMENT_VIEWS Extract calibrated camera regions without resizing or rescaling.
origins=calibration.view_origins;
sz=calibration.view_size;
images=zeros([sz,numel(viewIds)],'single');
for k=1:numel(viewIds)
    y=origins(viewIds(k),1); x=origins(viewIds(k),2);
    images(:,:,k)=single(raw(y:y+sz(1)-1,x:x+sz(2)-1));
end
end
