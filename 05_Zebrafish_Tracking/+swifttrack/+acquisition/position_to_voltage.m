function voltage = position_to_voltage(xy,lookup,cfg)
%POSITION_TO_VOLTAGE Return DAQ-ordered [Y X] voltage using calibrated lookup maps.
x=round(xy(1)); y=round(xy(2));
assert(x>=1 && y>=1 && x<=size(lookup.V_fitnew005,2) && y<=size(lookup.V_fitnew005,1), ...
    'Target is outside the voltage lookup map.');
voltage=[lookup.V_fitnew057(y,x),lookup.V_fitnew005(y,x)]+cfg.tracking.voltage_offset_yx;
assert(all(isfinite(voltage)) && all(voltage>=cfg.hardware.voltage_limits(1) & voltage<=cfg.hardware.voltage_limits(2)), ...
    'Requested voltage is outside the configured range.');
end
