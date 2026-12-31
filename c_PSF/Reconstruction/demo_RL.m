function volumes = demo_RL(useGPU,solver)
% Reconstruct frame 10 from seven views using the measured field 5 PSFs.
% demo_RL(false) runs on the CPU and returns one Y-by-X-by-Z volume per group.
if nargin<1, useGPU=exist('canUseGPU','file')~=0 && canUseGPU; end
if nargin<2, solver=@swiftrecon.rl_reconstruct; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root,'c_PSF'));
load(fullfile(root,'data','RL','views.mat'),'images');
psfFile=fullfile(root,'data','psf_BFOV.mat');
cfg=struct('iterations',15,'snr',200,'use_gpu',useGPU);
volumes=cell(1,2);
for group=1:2
    [psf,ids]=swiftpsf.load_bfov(psfFile,5,group);
    fprintf('FOV 5, group %d, %s\n',group,func2str(solver));
    volumes{group}=solver(images(:,:,ids),psf,cfg);
end
end
