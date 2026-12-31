function volumes = demo_RAW(useGPU)
% Segment and correct one camera frame, then reconstruct both focal groups.
% This recording uses its own 41-plane PSFs in data/RL.
if nargin<1, useGPU=exist('canUseGPU','file')~=0 && canUseGPU; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'a_PWA'));
folder=fullfile(root,'data','RL');
load(fullfile(folder,'calibration.mat'),'calibration');
raw=read_raw(fullfile(folder,'image.9.raw'),[5120 4000],'uint8');
views=segment_views(raw,calibration,1:7);
views=apply_pwa(views,5);
cfg=struct('iterations',10,'snr',200,'use_gpu',useGPU);
ids={[1 2 3 4],[1 5 6 7]};
volumes=cell(1,2);
for group=1:2
    images=views(:,:,ids{group});
    images(:,:,2:4)=images(:,:,2:4).*calibration.flat_field{group}(:,:,2:4);
    load(fullfile(folder,sprintf('psf_group%d.mat',group)),'psf');
    volumes{group}=swiftrecon.rl_reconstruct(images,psf,cfg);
end
end

function image = read_raw(filename,sensorSize,type)
%READ_RAW Read one headerless little-endian RAW image in MATLAB column order.
bytes=struct('uint8',1,'uint16',2);
info=dir(filename);
assert(~isempty(info) && info.bytes==prod(sensorSize)*bytes.(type), ...
    'Invalid RAW byte count: %s',filename);
fid=fopen(filename,'rb','ieee-le');
assert(fid>=0,'Cannot open: %s',filename);
cleanup=onCleanup(@() fclose(fid));
image=reshape(fread(fid,prod(sensorSize),['*' type]),sensorSize);
end

function images = segment_views(raw,calibration,viewIds)
%SEGMENT_VIEWS Extract calibrated camera regions without resizing or rescaling.
origins=calibration.view_origins;
sz=calibration.view_size;
images=zeros([sz,numel(viewIds)],'single');
for k=1:numel(viewIds)
    y=origins(viewIds(k),1); x=origins(viewIds(k),2);
    images(:,:,k)=single(raw(y:y+sz(1)-1,x:x+sz(2)-1));
end
end
