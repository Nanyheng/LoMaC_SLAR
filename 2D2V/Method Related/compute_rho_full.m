function rho = compute_rho_full(grid,f_ht)
%COMPUTE_RHO Compute the charge density ρ from a high-dimensional distribution f in HT format

    % Set function handles for contracting velocity modes using the midpoint rule
    % the velocity modes 
    F_list = cell(1,grid.d_v);
    for d = 1: grid.d_v
        F_list{d} = @(x) grid.h_mesh(grid.v_modes(d))*sum(x,1);  % midpoint rule integration
    end
    
     % Apply function handles to specified modes and squeeze out reduced dimensions
    rho = ht.evaluate_slice(ht.squeeze(ht.mode_apply_function(f_ht,F_list,grid.v_modes)),1:grid.N_mesh(grid.x_modes(1)),1:grid.N_mesh(grid.x_modes(2)));

end