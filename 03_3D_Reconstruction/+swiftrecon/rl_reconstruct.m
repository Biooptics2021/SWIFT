function volume = rl_reconstruct(images,psf,cfg)
%RL_RECONSTRUCT Multiview multiplicative RL update retained from the source scripts.
images=single(images); psf=single(psf);
[ny,nx,nv]=size(images); nz=size(psf,3);
assert(size(psf,4)==nv,'Image and PSF view counts differ.');
padding=[(ny-size(psf,1))/2,(nx-size(psf,2))/2,0];
assert(all(padding>=0 & padding==fix(padding)),'Invalid PSF padding.');
if ~any(images(:)), volume=zeros(ny,nx,nz,'single'); return; end
if cfg.use_gpu, images=gpuArray(images); psf=gpuArray(psf); end
power=sum(psf(:));
powerZ=sum(sum(sum(psf,1),2),4);
if any(powerZ(:)<=0), error('A PSF depth has zero energy.'); end
kernels=cell(1,nv);
for v=1:nv
    kernels{v}=fft2(ifftshift(ifftshift(padarray(psf(:,:,:,v),padding,0,'both'),1),2));
end
volume=ones(ny,nx,nz,'like',images);
for iteration=1:cfg.iterations
    spectrum=fft2(volume);
    estimate=zeros(ny,nx,nv,'like',images);
    for v=1:nv
        estimate(:,:,v)=sum(real(ifft2(kernels{v}.*spectrum)),3);
    end
    estimate=estimate/(power/nz);
    denominator=estimate+mean(estimate(:))/cfg.snr;
    ratio=images./denominator;
    update=zeros(size(volume),'like',volume);
    for v=1:nv
        update=update+max(real(ifft2(fft2(repmat(ratio(:,:,v),1,1,nz)).*conj(kernels{v}))),0)./powerZ;
    end
    volume=volume.*update;
end
if cfg.use_gpu, volume=gather(volume); end
end
