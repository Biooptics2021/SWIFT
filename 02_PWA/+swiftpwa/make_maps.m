function maps = make_maps(pwa,imageSize,convention)
%MAKE_MAPS Return source-pixel coordinates for inverse image resampling.
assert(isequal(size(pwa),[6 2]),'pwa must be 6-by-2: dy, dx.');
assert(ismember(convention,{'dy_dx_sequential','simultaneous'}),'Unknown warp convention.');
[x,y]=meshgrid(1:imageSize(2),1:imageSize(1));
maps.x=repmat(x,1,1,7); maps.y=repmat(y,1,1,7);
for view=2:7
    dy=swiftpwa.evaluate(pwa{view-1,1},x,y);
    if strcmp(convention,'dy_dx_sequential'), fitY=y+dy; else, fitY=y; end
    dx=swiftpwa.evaluate(pwa{view-1,2},x,fitY);
    maps.x(:,:,view)=x+dx;
    maps.y(:,:,view)=y+dy;
end
maps.convention=convention;
end
