function model = numeric_model(surface)
%NUMERIC_MODEL Convert a MATLAB polynomial surface to portable coefficients.
names=coeffnames(surface);
powers=zeros(numel(names),2);
for k=1:numel(names)
    token=regexp(names{k},'^p(\d)(\d)$','tokens','once');
    assert(~isempty(token),'Unsupported coefficient: %s',names{k});
    powers(k,:)=[str2double(token{1}),str2double(token{2})];
end
model=struct('coefficients',coeffvalues(surface),'powers',powers);
end
