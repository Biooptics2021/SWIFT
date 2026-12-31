function wave = objective_field(cfg)
%OBJECTIVE_FIELD Evaluate the archived on-axis Debye integral on a symmetric grid.
assert(cfg.na>0 && cfg.na<=cfg.refractive_index && cfg.wavelength_m>0 && ...
    cfg.magnification>0 && cfg.objective_focal_length_m>0 && cfg.sampling_m>0, ...
    'Invalid optical parameters.');
assert(numel(cfg.grid_size)==2 && all(mod(cfg.grid_size,2)==1), ...
    'Use an odd grid to retain the on-axis sample.');
[column,row]=meshgrid((1:cfg.grid_size(2))-(cfg.grid_size(2)+1)/2, ...
    (1:cfg.grid_size(1))-(cfg.grid_size(1)+1)/2);
[radiusSquared,~,index]=unique(row.^2+column.^2);
radius=sqrt(radiusSquared)*cfg.sampling_m/cfg.magnification;
k=2*pi*cfg.refractive_index/cfg.wavelength_m;
alpha=asin(cfg.na/cfg.refractive_index);
wave=complex(zeros([cfg.grid_size,numel(cfg.z_um)]));
for plane=1:numel(cfg.z_um)
    z=cfg.z_um(plane)*1e-6;
    prefactor=cfg.magnification/(cfg.objective_focal_length_m*cfg.wavelength_m)^2*exp(-1i*k*z);
    values=complex(zeros(size(radius)));
    for point=1:numel(radius)
        integrand=@(theta)sqrt(cos(theta)).*(1+cos(theta)).*sin(theta).* ...
            exp(-2i*k*z*sin(theta/2).^2).*besselj(0,k*radius(point)*sin(theta));
        values(point)=prefactor*integral(integrand,0,alpha);
    end
    wave(:,:,plane)=reshape(values(index),cfg.grid_size);
end
end
