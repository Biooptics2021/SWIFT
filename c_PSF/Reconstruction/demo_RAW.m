function volumes = demo_RAW(useGPU)
% Segment and correct one camera frame, then reconstruct both focal groups.
% This recording uses its own 41-plane PSFs in data/RL.
if nargin<1, useGPU=exist('canUseGPU','file')~=0 && canUseGPU; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'a_PWA'));
folder=fullfile(root,'data','RL');
load(fullfile(folder,'calibration.mat'),'calibration');
raw=swiftrecon.read_raw(fullfile(folder,'image.9.raw'),[5120 4000],'uint8');
views=swiftrecon.segment_views(raw,calibration,1:7);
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
