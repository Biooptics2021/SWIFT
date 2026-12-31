function s = demo_scattering(frame)
% Project the same fluorescent volume with and without attenuation and a halo.
% Compare the seven views using both full-image and interior RMS contrast.
if nargin==0, frame=10; end
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'b_DVE'),fullfile(root,'c_PSF'))
source=single(simulate_volume(frame))/65535;
file=fullfile(root,'data','psf_BFOV.mat');
g1=swiftpsf.load_bfov(file,5,1);
g2=swiftpsf.load_bfov(file,5,2);
assert(isequal(g1(:,:,1:21,1),g2(:,:,31:51,1)))
knots=-10:4:310;
bank=zeros(99,101,numel(knots),7,'single');
bank(:,:,1:51,[1 5 6 7])=g2;
bank(:,:,31:81,1:4)=g1;
bank=bank/max(sum(bank,[1 2]),[],'all');

% Integrate 1 um source voxels over the detector pixels.
pitch=4.5/3.47;
width=size(source,1);
n=round(width/pitch);
edges=(width-n*pitch)/2+(0:n)*pitch;
x=0:width-1;
A=single(max(0,min(edges(2:end)',x+1)-max(edges(1:end-1)',x)));
z=(1:size(source,3))-.5;
T=exp(-z/380);
h=.20*(1-exp(-z/180));
sigma=18/pitch;
sz=[n+98 n+100];
spectrum=zeros([sz 3 7],'single');
for k=1:numel(knots)
    planes=find(abs(z-knots(k))<4);
    if isempty(planes), continue; end
    w=max(0,1-abs(z(planes)-knots(k))/4);
    weights=[w; w.*T(planes); w.*T(planes).*h(planes)];
    block=reshape(source(:,:,planes),[],numel(planes));
    bands=reshape(block*single(weights'),width,width,3);
    image=zeros(n,n,3,'single');
    for b=1:3
        image(:,:,b)=A*bands(:,:,b)*A';
    end
    light=fft2(image,sz(1),sz(2));
    for v=1:7
        kernel=bank(:,:,k,v);
        if ~any(kernel(:)), continue; end
        otf=fft2(kernel,sz(1),sz(2));
        spectrum(:,:,:,v)=spectrum(:,:,:,v)+light.*otf;
    end
end
% Redistribute a fraction of the attenuated light, before the final crop.
proj=max(real(ifft2(spectrum)),0);
rows=49+(1:n); cols=50+(1:n);
s.clear=reshape(proj(rows,cols,1,:),n,n,7);
s.attenuated=reshape(proj(rows,cols,2,:),n,n,7);
s.scattered=zeros(n,n,7,'single');
for v=1:7
    halo=proj(:,:,3,v);
    blur=imgaussfilt(halo,sigma,'Padding',0);
    s.scattered(:,:,v)=s.attenuated(:,:,v)-halo(rows,cols)+blur(rows,cols);
end
s.z_um=z;
s.transmission=T;
s.halo_fraction=h;
s.sigma_um=18;
s.pixel_um=pitch;
s.frame=frame;
% Report both fields. A finite specimen also darkens the image edges.
margin=ceil(2*sigma);
interior=margin+1:n-margin;
s.interior_px=interior;
s.rms_contrast=zeros(7,3);
s.interior_contrast=zeros(7,3);
for v=1:7
    a=[reshape(s.clear(:,:,v),[],1),reshape(s.attenuated(:,:,v),[],1),...
       reshape(s.scattered(:,:,v),[],1)];
    a=double(a);
    s.rms_contrast(v,:)=std(a,1,1)./mean(a,1);
    a=reshape(a,n,n,3);
    b=reshape(a(interior,interior,:),[],3);
    s.interior_contrast(v,:)=std(b,1,1)./mean(b,1);
end
fprintf('Central view RMS contrast: %.4f / %.4f / %.4f\n',s.rms_contrast(1,:))
fprintf('Interior RMS contrast: %.4f / %.4f / %.4f\n',s.interior_contrast(1,:))
if nargout==0
    figure
    montage(cat(4,s.clear(:,:,1),s.attenuated(:,:,1),s.scattered(:,:,1)),...
        'Size',[1 3],'DisplayRange',[0 max(s.clear(:,:,1),[],'all')])
    title('Clear                  Attenuation           Attenuation + halo')
end
end
