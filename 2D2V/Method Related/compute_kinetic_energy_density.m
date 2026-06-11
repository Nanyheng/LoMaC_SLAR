function K = compute_kinetic_energy_density(grid,f_ht)
%COMPUTE_KINETIC_ENERGY_DENSITY Compute the current density J from a high-dimensional distribution f in HT format

    % Set function handles for contracting velocity modes using the midpoint rule
    % the velocity modes 
    F_list = cell(1,grid.d_v);
    for d = 1: grid.d_v
        F_list{d} = @(x) grid.h_mesh(grid.v_modes(d))*sum(x,1);  % midpoint rule integration
    end

    K_ = cell(1,grid.d_v);
     % Apply function handles to specified modes and squeeze out reduced dimensions
    for i = 1: grid.d_v
        d      = grid.v_modes(i);                 % velocity mode index

        % Clone default integration handles and insert weighted velocity integral
        F_list_d = F_list;
        F_list_d{i} = @(x) 0.5*grid.h_mesh(d) * sum(x .* grid.v{i}(:).^2, 1);  % vectorized: apply v_i(x)·f

        % Evaluate integrated scalar: ∫∫ f(x,v) v_i dx dv
        K_{i} = ht.evaluate_slice(ht.squeeze(ht.mode_apply_function(f_ht,F_list_d,grid.v_modes)),1:grid.N_mesh(grid.x_modes(1)),1:grid.N_mesh(grid.x_modes(2)));
    end

    K = K_{1} + K_{2};

end