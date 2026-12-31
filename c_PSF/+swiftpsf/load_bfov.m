function [psf, viewIds] = load_bfov(filename, fov, group)
%LOAD_BFOV Read one focal group and subvolume from the archived measured PSF.
fields = {'psf_parts_fovs1','psf_parts_fovs2'};
views = {[1 2 3 4],[1 5 6 7]};
field = fields{group};
data = load(filename,field);
assert(isfield(data,field) && isequal(size(data.(field)),[99 101 51 4 9]), ...
    'Expected the archived measured BFOV PSF arrays.');
psf = data.(field)(:,:,:,:,fov);
viewIds = views{group};
end
