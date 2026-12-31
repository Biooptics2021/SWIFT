function volumes = demo_accelerated(useGPU)
% Run the same two focal groups with bounded extrapolation.
if nargin<1, useGPU=exist('canUseGPU','file')~=0 && canUseGPU; end
volumes=demo_RL(useGPU,@swiftrecon.rl_accelerated);
end
