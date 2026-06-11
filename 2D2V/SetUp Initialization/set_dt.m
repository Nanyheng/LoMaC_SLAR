function [dt, t_new] = set_dt(cfg,grid,state)
%SET_DT Compute time step size corresponding to the current "kinetic
%velocity field" and update simulation time for the Vlasov–Poisson system

    % It is generally difficult to evaluate the maximum absolut value of
    % each electric field component. We use E_avg ≈ ||E|| / sqrt(N_x * N_y)
    % to estimate overall magnitude of these compoments. Such strategy 
    % is acceptable because semi-Lagrangian schemes are not sensitive
    % to large time steppings.
    E1_aver = real(norm(state.E_field{1},'fro')/sqrt(prod(grid.N_mesh(grid.x_modes))));
    E2_aver = real(norm(state.E_field{2},'fro')/sqrt(prod(grid.N_mesh(grid.x_modes))));

    % Compute time step from combined velocity and field terms (CFL condition)
    dt = cfg.time.CFL/(grid.vmax/grid.h_mesh(grid.x_modes(1))+grid.vmax/grid.h_mesh(grid.x_modes(2))+E1_aver/grid.h_mesh(grid.v_modes(1))+E2_aver/grid.h_mesh(grid.v_modes(2)));

    % dt = cfg.time.CFL / (grid.vmax/grid.h_mesh(1) + max(abs(state.E_field{1}(:))) / grid.h_mesh(2));


    % Adjust if final time would be exceeded
    if state.t + dt > cfg.time.T
        dt = cfg.time.T - state.t;
    end

    % Updated time
    t_new = state.t + dt;

end