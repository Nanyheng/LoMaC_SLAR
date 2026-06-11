function energy_kinetic = compute_kinetic_energy(grid,f_ht)
%COMPUTE_KINETIC_ENERGY Compute the kinetic energy of a high-dimensional distribution f in HT format

    % Midpoint integration for each dimension
    F_list = cell(1, grid.d);
    index_ = cell(1, grid.d);
    for d = 1: grid.d
        F_list{d}  = @(x) grid.h_mesh(d) * sum(x, 1);  % apply 1D midpoint integration
        index_{d}  = 1;                           % scalar index to evaluate final result
    end

    % Initialize output container
    energy_kinetic_components = zeros(1,grid.d_x);

    for i = 1: grid.d_v
        d      = grid.v_modes(i);                 % velocity mode index

        % Clone default integration handles and insert weighted velocity integral
        F_list_d = F_list;
        F_list_d{d} = @(x) grid.h_mesh(d) * sum(x .* grid.v{i}(:).^2, 1);  % vectorized: apply v_i(x)·f

        % Evaluate integrated scalar: ∫∫ f(x,v) v_i dx dv
        energy_kinetic_components(d) = ht.evaluate_index(ht.mode_apply_function(f_ht,F_list_d,1:grid.d),index_{:});
    end

    % Assign output
    energy_kinetic = 0.5 * sum(energy_kinetic_components);

end