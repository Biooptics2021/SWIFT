function swift_setup
% Run from the SWIFT folder before using the examples.
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'a_PWA'),fullfile(root,'b_DVE'),...
    fullfile(root,'c_PSF'),fullfile(root,'c_PSF','Reconstruction'),...
    fullfile(root,'d_Zebrafish'),fullfile(root,'e_Mouse_cortex'));
end
