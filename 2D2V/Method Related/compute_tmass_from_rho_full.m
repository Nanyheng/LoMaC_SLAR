function total_mass = compute_tmass_from_rho_full(grid,rho)
%COMPUTE_TMASS Compute the total mass (integral) of charge density



    % Apply integration along all modes, then evaluate scalar at index (1,1,...)
    total_mass = sum(rho(:))*prod(grid.h_mesh(grid.x_modes));

end