function measured = demo_PSF()
% Estimate both focal groups from a bead scan. Simulations are separate.
measured=process_psf(measured_config());
process_psf(objective_config());
process_psf(simulation_config());
end
