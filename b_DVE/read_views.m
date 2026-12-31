function views = read_views(folder)
% Apply the cropped illumination maps to views 0, 11, 12 and 13.
% Each output matrix is time by pixel, in MATLAB column order on the 512 grid.
labels=[0 11 12 13];
load(fullfile(folder,'Fall.mat'),'flat');
views=cell(1,4);
for j=1:4
    if j==1
        file=Tiff(fullfile(folder,'view_0.tif'),'r');
        closeFile=onCleanup(@()close(file));
        movie=zeros(512,512,1070,'uint16');
        for t=1:1070
            movie(:,:,t)=read(file);
            if t<1070, nextDirectory(file); end
        end
        clear closeFile
        type='single';
    else
        load(fullfile(folder,sprintf('view_%d.mat',labels(j))),'movie');
        type='uint16';
    end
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
