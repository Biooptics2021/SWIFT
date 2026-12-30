function corrected = apply_maps(images,maps)
%APPLY_MAPS Sample source images with cubic interpolation and zero outside.
assert(isequal(size(images),size(maps.x),size(maps.y)),'Image and map sizes must match.');
corrected=zeros(size(images),'single');
for view=1:size(images,3)
    corrected(:,:,view)=interp2(single(images(:,:,view)),maps.x(:,:,view),maps.y(:,:,view),'cubic',0);
end
end
