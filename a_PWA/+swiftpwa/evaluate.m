function values = evaluate(model,x,y)
%EVALUATE Evaluate numeric polynomial coefficients at paired coordinates.
values=zeros(size(x));
for k=1:size(model.powers,1)
    values=values+model.coefficients(k).*x.^model.powers(k,1).*y.^model.powers(k,2);
end
end
