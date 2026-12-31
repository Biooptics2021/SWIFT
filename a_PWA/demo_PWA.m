function result = demo_PWA()
% Fit the six side-view displacements from bead images and correct one field.
% The returned maps contain the source X and Y pixel coordinates for each view.
cfg=pwa_config();
result=calibrate_pwa(cfg);
if nargout==0
    load(cfg.input_file,'bead_views');
    figure
    subplot(1,2,1); imshowpair(bead_views(:,:,1),bead_views(:,:,2)); title('Before')
    subplot(1,2,2); imshowpair(result.corrected(:,:,1),result.corrected(:,:,2)); title('After')
end
for view=1:6
    dy=result.quality{view,1};
    dx=result.quality{view,2};
    fprintf('View %d: %d matches, RMS residual (y,x) = (%.3f, %.3f) px\n',...
        view+1,dy.n,dy.rmse,dx.rmse);
end
end
