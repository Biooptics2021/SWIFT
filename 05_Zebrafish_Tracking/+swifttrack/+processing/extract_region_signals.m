function values = extract_region_signals(volume,atlas)
%EXTRACT_REGION_SIGNALS Mean fluorescence with original atlas weights preserved.
% TIFF volume: Y x X x Z. Atlas indices: X x Y x Z, MATLAB column-major.
image = permute(single(volume),[2 1 3]);
assert(isequal(size(image),double(atlas.volume_size)), ...
    'Image and atlas spatial dimensions differ.');
n = numel(atlas.region_ids);
values = zeros(n,1);
for r=1:n
    indices = atlas.indices{r};
    if isempty(indices), continue; end
    samples = image(indices);
    if isfield(atlas,'weights')
        samples = samples.*single(atlas.weights{r});
    end
    values(r) = double(sum(samples,'native')) / numel(indices);
end
end
