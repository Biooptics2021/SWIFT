function views = read_views(file)
% One 512 x 512 x 1070 movie per view. Return time by pixel for DVE.
s=matfile(file);
labels=s.view_ids;
flat=s.flat;
views=cell(1,4);
for j=1:4
    movie=s.movies(:,:,:,j);
    % Keep the original numeric precision of the reference and side views.
    if j==1, type='single'; else, type='uint16'; end
    data=zeros(1070,512*512,type);
    for t=1:20:1070
        ii=t:min(t+19,1070);
        a=single(movie(:,:,ii)).*flat(:,:,j);
        data(ii,:)=reshape(a,[],numel(ii)).';
    end
    views{j}=data;
    clear data movie
    fprintf('Loaded view %d\n',labels(j));
end
end
