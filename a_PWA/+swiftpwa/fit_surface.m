function [model,quality] = fit_surface(x,y,z,cfg)
%FIT_SURFACE Fit an explicit robust polynomial, independent of MATLAB path order.
assert(ismember(cfg.surface_type,{'poly11','poly22'}),'Choose poly11 or poly22.');
x=x(:); y=y(:); z=z(:);
valid=isfinite(x)&isfinite(y)&isfinite(z);
x=x(valid); y=y(valid); z=z(valid);
powers=[0 0;1 0;0 1];
if strcmp(cfg.surface_type,'poly22'), powers=[powers;2 0;1 1;0 2]; end
design=zeros(numel(x),size(powers,1));
for k=1:size(powers,1), design(:,k)=x.^powers(k,1).*y.^powers(k,2); end
assert(numel(x)>size(design,2) && rank(design)==size(design,2), ...
    'Insufficient independent observations for %s.',cfg.surface_type);
options=fitoptions('Method','LinearLeastSquares','Robust',cfg.robust);
lastwarn('');
[surface,gof]=fit([x,y],z,fittype(cfg.surface_type),options);
[fitWarning,warningId]=lastwarn;
model=numeric_model(surface);
residual=z-swiftpwa.evaluate(model,x,y);
quality=struct('n',numel(z),'rmse',sqrt(mean(residual.^2)), ...
    'median_absolute_residual',median(abs(residual)),'gof',gof, ...
    'fit_warning',fitWarning,'warning_id',warningId);
end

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
