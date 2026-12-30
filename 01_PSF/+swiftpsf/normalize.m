function psf = normalize(psf,mode)
%NORMALIZE Preserve scale or normalize total energy jointly across views per depth.
switch mode
    case 'none'
    case 'joint_plane_sum'
        for plane=1:size(psf,3)
            total=sum(double(psf(:,:,plane,:)),'all');
            assert(total>0,'A depth plane has zero energy.');
            psf(:,:,plane,:)=psf(:,:,plane,:)/total;
        end
    otherwise
        error('Unknown normalization: %s',mode);
end
end
