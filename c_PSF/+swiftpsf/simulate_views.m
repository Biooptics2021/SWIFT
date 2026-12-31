function psf = simulate_views(wave,centersRC,cfg)
%SIMULATE_VIEWS Filter the complex-field spectrum with calibrated circular pupils.
assert(all(cfg.padded_size>= [size(wave,1),size(wave,2)]) && ...
    all(mod(cfg.padded_size,2)==1) && all(mod(cfg.reference_padded_size,2)==1), ...
    'Use odd pupil grids at least as large as the input field.');
ratio=cfg.padded_size./cfg.reference_padded_size;
assert(abs(ratio(1)-ratio(2))<1e-12,'Pupil-grid scaling must be isotropic.');
center=(cfg.padded_size+1)/2;
referenceCenter=(cfg.reference_padded_size+1)/2;
centersRC=center+(centersRC-referenceCenter).*ratio;
radii=cfg.pupil_radii*ratio(1);
assert(all(centersRC(:,1)-radii.'>=1 & centersRC(:,1)+radii.'<=cfg.padded_size(1)) && ...
    all(centersRC(:,2)-radii.'>=1 & centersRC(:,2)+radii.'<=cfg.padded_size(2)), ...
    'A pupil aperture exceeds the Fourier grid.');
first=floor((cfg.padded_size-[size(wave,1),size(wave,2)])/2)+1;
rows=first(1)+(0:size(wave,1)-1); cols=first(2)+(0:size(wave,2)-1);
cropFirst=floor((cfg.padded_size-cfg.crop_size)/2)+1;
cropRows=cropFirst(1)+(0:cfg.crop_size(1)-1);
cropCols=cropFirst(2)+(0:cfg.crop_size(2)-1);
psf=zeros([cfg.output_size,size(wave,3),size(centersRC,1)],'single');
row=(1:cfg.padded_size(1)).'; column=1:cfg.padded_size(2);
for plane=1:size(wave,3)
    padded=complex(zeros(cfg.padded_size));
    padded(rows,cols)=wave(:,:,plane);
    spectrum=fftshift(fft2(padded));
    clear padded;
    for view=1:size(centersRC,1)
        mask=(row-centersRC(view,1)).^2+(column-centersRC(view,2)).^2<radii(view)^2;
        field=ifft2(ifftshift(spectrum.*mask));
        intensity=abs(field(cropRows,cropCols)).^2;
        image=imresize(intensity,cfg.intermediate_size,'bicubic');
        if cfg.transpose_output, image=image.'; end
        if cfg.flip_rows, image=flipud(image); end
        image=imresize(image*cfg.intensity_scale,cfg.output_size,'bicubic');
        psf(:,:,plane,view)=single(max(image,0)); % Remove bicubic interpolation undershoot.
    end
end
end
