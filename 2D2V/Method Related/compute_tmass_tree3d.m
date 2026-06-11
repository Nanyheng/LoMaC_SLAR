function total_mass = compute_tmass_tree3d(grid,f_ht)
%COMPUTE_TMASS Compute the total mass (integral) of charge density

    % Midpoint integration for each dimension
    F_list = cell(1, 3);
    index_ = cell(1, 3);
    for d = 1: 3
        F_list{d}  = @(x) sum(x, 1);  % apply 1D midpoint integration
        index_{d}  = 1;                           % scalar index to evaluate final result
    end

    total_mass = prod(grid.h_mesh)*ht.evaluate_index(ht.mode_apply_function(f_ht,F_list,[1 2 3]),index_{:});


end