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
