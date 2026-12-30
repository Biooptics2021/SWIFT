function [pwa,quality] = fit_views(matches,cfg)
%FIT_VIEWS Fit dy and dx for each non-reference view.
pwa=cell(6,2); quality=cell(6,2);
for view=1:6
    valid=all(isfinite(matches.displacement(:,view,:)),3);
    xy=matches.reference_xy(valid,:);
    for axis=1:2
        values=matches.displacement(valid,view,3-axis);
        [pwa{view,axis},quality{view,axis}]=swiftpwa.fit_surface(xy(:,1),xy(:,2),values,cfg);
    end
end
end
