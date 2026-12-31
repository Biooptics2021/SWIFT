function value = load_variable(filename, name)
%LOAD_VARIABLE Read one variable from a MAT file.
data = load(filename,name);
value = data.(name);
end
