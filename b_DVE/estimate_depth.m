function out = estimate_depth(views,masks,F,cal)
% Refine each mask on the reference view and score its predicted side-view shifts.
% The depth score sums three trace correlations. Out-of-frame shifts are NaN.
z=-250:2.5:250;
x=cal.xz(1,:)'*z+cal.xz(2,:)';
y=cal.xy(1,:)'.*x+cal.xy(2,:)';
dx=x-x(1,:); dy=y-y(1,:);
n=numel(masks);
r=zeros(n,3,numel(z));
depth=nan(n,1); peak=nan(n,1);
circularity=zeros(n,1); solidity=zeros(n,1);
yx=cell(n,1); xy512=cell(n,1);

for i=1:n
    f=double(F(i,:))';
    [base,score,center]=refine_mask(views{1},masks{i},f);
    if ~any(base(:)), continue; end
    ref=unit(movmean(f,4));
    [r0,z0]=search(views,base,center,ref,dy,dx,z);
    if ~isfinite(z0), continue; end
    mask=base; curve=r0; zi=z0;

    % Keep the original depth if both boundary adjustments move it by >5 um.
    for limits=[.08 .05; .90 .80]
        trial=round_footprint(base,score,limits(1),limits(2));
        if isequal(base,trial), break; end
        [rt,zt]=search(views,trial,center,ref,dy,dx,z);
        if abs(zt-z0)<=5
            mask=trial; curve=rt; zi=zt;
            break
        end
    end
    r(i,:,:)=curve;
    depth(i)=zi;
    peak(i)=max(sum(curve,1),[],'omitnan');
    [circularity(i),solidity(i)]=shape(mask);
    [row,col]=find(mask);
    yx{i}=[row-45,col-46]+center;
    xy512{i}=round(yx{i}(:,[2 1]));  % Pixel indices on the cropped grid.
    if mod(i,50)==0, fprintf('Scored %d / %d\n',i,n); end
end
keep=peak>=2 & ~(circularity<.40 & solidity<.75);
out.keep=keep;
out.all_scores=peak;
out.z_grid_um=z;
out.depth_um=depth(keep);
out.peak_score=peak(keep);
out.per_view_r=r(keep,:,:);
out.masks_yx_dve=yx(keep);
out.masks_xy512=xy512(keep);
out.circularity=circularity(keep);
out.solidity=solidity(keep);
end

function [mask,score,center]=refine_mask(view,a,f)
[~,t]=max(movmean(f,4));
mass=double(view(t,a(:,1)+1+512*a(:,2)));
if sum(mass)==0
    mask=[]; score=[]; center=[]; return
end
center=mass*a/sum(mass);
p=floor(center+.5);
[Y,X]=ndgrid(-44:44,-45:45);
row=Y+p(1); col=X+p(2);
valid=find(row>=0 & row<512 & col>=0 & col<512);
idx=row(valid)+1+512*col(valid);
u=unit(f);
score=zeros(size(Y));
for k=1:512:numel(idx)
    ii=k:min(k+511,numel(idx));
    raw=double(view(:,idx(ii)));
    corr=u'*unit(movmean(raw,4,1));
    score(valid(ii))=max(0,corr).*max(0,raw(t,:));
end
score=score.*min(2.71828*exp(-(Y.^2+X.^2)/81),1);
top=maxk(score(:),min(200,round(.75*size(a,1))));
cc=bwconncomp(score>=top(end) & score>0,4);
[~,largest]=max(cellfun(@numel,cc.PixelIdxList));
mask=false(size(score));
if ~isempty(largest), mask(cc.PixelIdxList{largest})=true; end
end

function [r,zBest]=search(views,mask,center,ref,dy,dx,z)
[y,x]=find(mask);
offset=(y-45)+512*(x-46);
r=nan(3,numel(z));
for v=2:4
    pos=floor(center+[dy(v,:)' dx(v,:)']+.5);
    % Score only depths for which the full shifted mask fits in each view.
    inside=pos(:,1)+min(y)-45>=0 & pos(:,1)+max(y)-45<512 & ...
           pos(:,2)+min(x)-46>=0 & pos(:,2)+max(x)-46<512;
    if ~any(inside), continue; end
    [start,~,index]=unique(pos(inside,1)+1+512*pos(inside,2));
    signals=zeros(numel(ref),numel(start));
    data=views{v};
    for j=1:numel(start)
        signals(:,j)=mean(data(:,start(j)+offset),2);
    end
    c=ref'*unit(movmean(signals,4,1));
    r(v-1,inside)=c(index);
end
curve=sum(r,1);
zBest=mean(z(curve==max(curve,[],'omitnan')));
end

function u=unit(a)
u=a-mean(a,1);
u=u./max(sqrt(sum(u.^2,1)),1e-12);
end

function [c,s]=shape(mask)
% Four-direction Crofton perimeter and the area of the convex pixel hull.
K=[1/sqrt(2) 1 1/sqrt(2);1 0 1;1/sqrt(2) 1 1/sqrt(2)];
touch=conv2(double(mask),K,'same');
perimeter=pi/8*sum(sum(K(:))-touch(mask));
c=4*pi*nnz(mask)/perimeter^2;
[y,x]=find(mask);
xx=x+[-.5 .5 0 0]; yy=y+[0 0 -.5 .5];
h=convhull(xx(:),yy(:));
[X,Y]=meshgrid(min(x):max(x),min(y):max(y));
s=nnz(mask)/nnz(inpolygon(X,Y,xx(h),yy(h)));
end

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
