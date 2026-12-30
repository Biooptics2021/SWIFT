function voltage = decode_voltage(controllerVoltage)
%DECODE_VOLTAGE Convert controller voltages to the coordinates used in the calibration.
% This hardware convention is explicit and must not be applied twice.
assert(size(controllerVoltage,2)==2 && all(isfinite(controllerVoltage(:))), ...
    'Controller voltage must be a finite N-by-2 array.');
voltage=0.182-controllerVoltage(:,[2 1]);
end
