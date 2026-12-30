function image = read_raw(filename,sensorSize,type)
%READ_RAW Read one headerless little-endian RAW image in MATLAB column order.
bytes=struct('uint8',1,'uint16',2);
info=dir(filename);
assert(~isempty(info) && info.bytes==prod(sensorSize)*bytes.(type), ...
    'Invalid RAW byte count: %s',filename);
fid=fopen(filename,'rb','ieee-le');
assert(fid>=0,'Cannot open: %s',filename);
cleanup=onCleanup(@() fclose(fid));
image=reshape(fread(fid,prod(sensorSize),['*' type]),sensorSize);
end
