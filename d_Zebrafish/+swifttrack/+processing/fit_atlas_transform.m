function transform = fit_atlas_transform(annotations,cfg)
%FIT_ATLAS_TRANSFORM Fit moving-to-standard XY points in cropped image coordinates.
points = annotations.landmarks;
assert(isequal(size(points.moving_xy),size(points.standard_xy)), ...
    'Moving and standard point lists must match.');
assert(size(points.moving_xy,1)>=cfg.neighbors,'Insufficient matched points.');
assert(all(isfinite(points.moving_xy(:))) && all(isfinite(points.standard_xy(:))), ...
    'Landmarks must be finite; exclude CSV headers during import.');
transform = fitgeotform2d(points.moving_xy,points.standard_xy,cfg.method,cfg.neighbors);
end
