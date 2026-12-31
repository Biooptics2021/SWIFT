function out = round_footprint(mask,score,maxFraction,targetCircularity)
%ROUND_FOOTPRINT Compact a measured DVE component before side-view scoring.
% Exchange only boundary pixels, retaining area, 4-connectivity and peak.
% A zero budget returns the original mask. No intensity is synthesized.
if nargin<3, maxFraction=0.05; end
if nargin<4, targetCircularity=0.80; end
out=logical(mask);
n=nnz(out);
budget=floor(n*maxFraction);
if budget==0 || any(~isfinite(score(out))) || any(score(out)<=0), return; end
[y,x]=find(out);
ys=max(1,min(y)-1):min(size(mask,1),max(y)+1);
xs=max(1,min(x)-1):min(size(mask,2),max(x)+1);
base=out(ys,xs); m=base; a=double(score(ys,xs));
if bwconncomp(m,4).NumObjects~=1, return; end
cross=[0 1 0;1 0 1;0 1 0];
kernel=cross+[1 0 1;0 0 0;1 0 1]/sqrt(2);
floorScore=min(a(base));
% Never cross a gap, add a second satellite, or erase a high-score core.
allowed=~base & conv2(double(base),cross,'same')>0 & isfinite(a) & a>=.85*floorScore;
[~,peak]=max(a(:).*double(base(:)),[],'omitnan');
protected=~base | a>1.25*floorScore; protected(peak)=true;
[Y,X]=ndgrid(ys,xs);
dist2=((Y-mean(y)).^2+(X-mean(x)).^2)/(n/pi);
quality=0.9*(a/floorScore-1)-0.12*dist2;
for k=1:budget
    touch=conv2(double(m),kernel,'same');
    perimeter=(pi/8)*sum(sum(kernel(:))-touch(m));
    if 4*pi*n >= targetCircularity*perimeter^2, break; end
    count=conv2(double(m),cross,'same');
    drop=find(m & ~protected & count<4); drop=drop(:);
    add=find(~m & allowed & count>=2); add=add(:);
    if isempty(drop) || isempty(add), break; end
    % Difference in shared edges including diagonals (4-direction Crofton).
    dy=abs(Y(drop)-Y(add)'); dx=abs(X(drop)-X(add)');
    gain=touch(add)'-touch(drop)-double(dx+dy==1)-double(dx==1 & dy==1)/sqrt(2);
    dx=X(add)'-X(drop); dy=Y(add)'-Y(drop);
    drift=hypot(dx+sum(X(m))-sum(x),dy+sum(Y(m))-sum(y))/n;
    merit=gain+quality(add)'-quality(drop);
    merit(gain<=1e-9 | drift>.5)=-Inf;
    [~,order]=sort(merit(:),'descend');
    accepted=false;
    for p=order(:)'
        if merit(p)<=0, break; end
        [i,j]=ind2sub(size(merit),p);
        tmp=m; tmp(drop(i))=false; tmp(add(j))=true;
        if bwconncomp(tmp,4).NumObjects==1
            m=tmp; accepted=true; break
        end
    end
    if ~accepted, break; end
end
out(ys,xs)=m;
end
