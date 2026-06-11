function total_mass = compute_tmass(grid,f_ht)
%COMPUTE_TMASS Compute the total mass (integral) of charge density

    % Midpoint integration for each dimension
    F_list = cell(1, grid.d);
    index_ = cell(1, grid.d);
    for d = 1: grid.d
        F_list{d}  = @(x) grid.h_mesh(d) * sum(x, 1);  % apply 1D midpoint integration
        index_{d}  = 1;                           % scalar index to evaluate final result
    end

    total_mass = ht.evaluate_index(ht.mode_apply_function(f_ht,F_list,1:grid.d),index_{:});


end