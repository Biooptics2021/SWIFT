function measured = demo_PSF()
% Calibrate two focal groups from the bead scan and return the measured PSFs.
% The objective field and simulated views are saved separately in results/PSF.
measured=process_psf(measured_config());
process_psf(objective_config());
process_psf(simulation_config());
end
