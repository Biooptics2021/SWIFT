function [volume,t] = simulate_volume(frame)
% Render one frame from a cropped NAOMi source with fixed neuropil.
% Source grid: 1 um, Y x X x Z. Gains are sampled at 20 Hz.
if nargin==0, frame=10; end
root=fileparts(fileparts(mfilename('fullpath')));
s=load(fullfile(root,'data','Simulation','source.mat'));
t=s.times(frame);
[voxel,~,group]=unique(s.voxel);
emission=s.intensity.*s.gains(s.componentID,frame);
volume=s.neuropil;
volume(voxel)=volume(voxel)+single(accumarray(group,double(emission)));
volume=uint16(round(double(volume)*(65535/s.sourceCeiling)));
if nargout==0
    folder=fullfile(root,'results','Simulation');
    if ~isfolder(folder), mkdir(folder); end
    save(fullfile(folder,sprintf('volume_%03d.mat',frame)),'volume','t');
    figure
    imagesc(max(volume,[],3)); axis image off; colormap gray
    title(sprintf('Axial maximum, t = %.2f s',t))
end
end
