function volume = read_volume(filename)
%READ_VOLUME Read a scalar, multipage TIFF as rows x columns x depth.
info = imfinfo(filename);
assert(~isempty(info),'Empty TIFF: %s',filename);
first = imread(filename,1,'Info',info);
assert(ismatrix(first),'Only grayscale TIFF is supported.');
volume = zeros(size(first,1),size(first,2),numel(info),'like',first);
volume(:,:,1) = first;
for z = 2:numel(info)
    volume(:,:,z) = imread(filename,z,'Info',info);
end
end
