function volumes = demo_accelerated(useGPU)
% Run the same two focal groups as demo_RL with bounded Biggs-Andrews extrapolation.
if nargin<1, useGPU=exist('canUseGPU','file')~=0 && canUseGPU; end
volumes=demo_RL(useGPU,@rl_accelerated);
end

function volume = rl_accelerated(images,psf,cfg)
% Multiview RL with Biggs-Andrews extrapolation from the third update.
images=single(images); psf=single(psf);
[ny,nx,nv]=size(images); nz=size(psf,3);
padding=[(ny-size(psf,1))/2,(nx-size(psf,2))/2,0];
if ~any(images(:)), volume=zeros(ny,nx,nz,'single'); return; end
if cfg.use_gpu, images=gpuArray(images); psf=gpuArray(psf); end
power=sum(psf(:))/nz;
powerZ=sum(sum(sum(psf,1),2),4);
kernels=cell(1,nv);
for v=1:nv
    h=padarray(psf(:,:,:,v),padding,0,'both');
    kernels{v}=fft2(ifftshift(ifftshift(h,1),2));
end
volume=ones(ny,nx,nz,'like',images);
for k=1:cfg.iterations
    probe=volume;
    if k>=3
        curvature=sum(olderResidual.^2,'all');
        momentum=sum(residual.*olderResidual,'all')/max(curvature,1e-20);
        momentum=min(max(momentum,0),.8);
        probe=max(volume+momentum.*(volume-previous),0);
    end
    spectrum=fft2(probe);
    estimate=zeros(ny,nx,nv,'like',images);
    for v=1:nv
        estimate(:,:,v)=real(ifft2(sum(kernels{v}.*spectrum,3)))/power;
    end
    ratio=images./(estimate+mean(estimate(:))/cfg.snr);
    update=zeros(size(volume),'like',volume);
    for v=1:nv
        update=update+max(real(ifft2(fft2(ratio(:,:,v)).*conj(kernels{v}))),0)./powerZ;
    end
    previous=volume;
    volume=probe.*update;
    if k>=2, olderResidual=residual; end
    residual=volume-probe;
end
if cfg.use_gpu, volume=gather(volume); end
end
