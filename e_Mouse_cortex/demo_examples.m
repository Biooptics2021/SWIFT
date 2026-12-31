function out = demo_examples()
% Show four selected cortical cells, their view traces and archived DVE scores.
% The gray traces are selected nearby controls. Use demo_cortex for annuli.
root=fileparts(fileparts(mfilename('fullpath')));
s=load(fullfile(root,'data','Cortex','examples.mat'));
out.roi_id=s.roi_id;
out.view_r=nan(4,3);
out.control_r=nan(4,3);
[~,peak]=max(s.score,[],1);
out.depth_um=s.depth_um(sub2ind(size(s.score),peak,1:4));
for k=1:4
    r=corrcoef(s.traces(:,:,k));
    out.view_r(k,:)=r(1,2:4);
    if k<=2
        r=corrcoef([s.traces(:,1,k),s.control(:,:,k)]);
        out.control_r(k,:)=r(1,2:4);
    end
end
if nargout, return; end

figure('Color','w','Position',[60 90 1240 700])
tiledlayout(4,9,'TileSpacing','compact','Padding','compact')
ink=[0.07 0.10 0.14; 0.15 0.46 0.74; 0.81 0.34 0.18; 0.00 0.52 0.52];
for k=1:4
    for v=1:4
        nexttile
        image(s.images{k,v}); axis image off; hold on
        if k>=3
            other=s.outline{7-k,v};
            plot(other(:,1),other(:,2),'--','Color',[1 .81 .25])
        end
        edge=s.outline{k,v};
        plot(edge(:,1),edge(:,2),'Color',[.35 .93 1],'LineWidth',1.2)
        if v==1
            title(sprintf('ROI %d',s.roi_id(k)))
        else
            title(sprintf('View %d-%d',s.group(k),v-1))
        end
    end
    nexttile([1 3]); hold on
    signals=s.traces(:,:,k);
    if k<=2, signals=[signals s.control(:,:,k)]; end
    f0=median(signals,1);
    dff=(signals-f0)./f0;
    for v=1:4
        offset=(4-v)*.42;
        if k<=2 && v>1
            plot(s.time_s,offset+dff(:,v+3),'Color',[.70 .70 .70])
        end
        plot(s.time_s,offset+dff(:,v),'Color',ink(v,:))
    end
    xlim([0 s.time_s(end)]); yticks([]); ylabel('\DeltaF/F')
    label=sprintf('sub-VoV%d    r = %.3f',s.subvolume(k),mean(out.view_r(k,:)));
    if k<=2
        label=sprintf('%s    control = %.3f',label,mean(out.control_r(k,:)));
    end
    title(label)
    if k==4, xlabel('Time (s)'); end
    nexttile([1 2])
    plot(s.depth_um(:,k),s.score(:,k),'Color',ink(2,:),'LineWidth',1.3)
    xlim([-160 160]); box off
    xline(out.depth_um(k),'--','Color',ink(3,:))
    title(sprintf('%+g \\mum',out.depth_um(k)))
    ylabel('Sum of r')
    if k==4, xlabel('Relative depth (\mum)'); end
end
end
