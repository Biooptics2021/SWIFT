function fallFile = run_suite2p(python)
% Optional FOV8 extraction. Supply the Python executable for Suite2p 0.10.3.
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'results','FOV8','extraction');
if ~isfolder(out), mkdir(out); end
% On Windows, use the libraries of the selected conda environment.
prefix='';
dlls=fullfile(fileparts(python),'Library','bin');
if ispc && isfolder(dlls)
    win=getenv('SystemRoot');
    dirs={fileparts(python),dlls,fullfile(fileparts(python),'Scripts'),fullfile(win,'System32'),win};
    prefix=sprintf('set "PATH=%s" && ',strjoin(dirs,pathsep));
end
[status,info]=system(sprintf('"%s" -m pip show suite2p',python));
assert(status==0 && contains(info,'Version: 0.10.3'),'Suite2p 0.10.3 is required.');
location=regexp(info,'Location: ([^\r\n]+)','tokens','once');

% The stock reader skips a partial 500-frame batch. Read 1070 as one batch
% to use all 107 complete ten-frame bins, without changing the installation.
tmp=tempname;
mkdir(tmp);
oldPath=getenv('PYTHONPATH');
oldDir=pwd;
cleanup=onCleanup(@()restore(tmp,oldDir,oldPath));
copyfile(fullfile(strtrim(location{1}),'suite2p'),fullfile(tmp,'suite2p'));
reader=fullfile(tmp,'suite2p','io','binary.py');
src=fileread(reader);
key='min(np.sum(good_frames), 500)';
assert(contains(src,key),'Unexpected Suite2p binary reader.');
fid=fopen(reader,'w','n','UTF-8');
fprintf(fid,'%s',strrep(src,key,strrep(key,'500','1070')));
fclose(fid);
setenv('PYTHONPATH',[tmp pathsep oldPath]);
cd(fullfile(root,'data','FOV8'));
cmd=sprintf('"%s" -u -m suite2p --ops settings.npy --db input.npy --save_path0 "%s" --fast_disk "%s"',python,out,out);
status=system([prefix cmd]);
fallFile=fullfile(out,'suite2p','plane0','Fall.mat');
assert(status==0 && isfile(fallFile),'Suite2p extraction failed.');
end

function restore(tmp,folder,oldPath)
cd(folder);
setenv('PYTHONPATH',oldPath);
rmdir(tmp,'s');
end
