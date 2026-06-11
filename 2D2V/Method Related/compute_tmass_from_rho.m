function total_mass = compute_tmass_from_rho(grid,rho_ht)
%COMPUTE_TMASS Compute the total mass (integral) of an HT-represented
%charge density

    % Define integration function handles for each mode (midpoint rule)
    F_list = cell(1, grid.d_x);
    index_ = cell(1, grid.d_x);
    for d = 1: grid.d_x
        F_list{d}  = @(x) grid.h_mesh(grid.x_modes(d)) * sum(x, 1);  % apply 1D midpoint integration
        index_{d}  = 1;                                % scalar index to evaluate final result
    end

    % Apply integration along all modes, then evaluate scalar at index (1,1,...)
    total_mass = ht.evaluate_index(ht.mode_apply_function(rho_ht,F_list,1:grid.d_x),index_{:});

end