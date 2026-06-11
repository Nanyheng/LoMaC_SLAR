function [dt, t_new, flag] = set_dt_accuracy(cfg,grid,state,flag)


    E1_aver = real(norm(state.E_field{1})/sqrt(prod(grid.N_mesh(grid.x_modes))));
    E2_aver = real(norm(state.E_field{2})/sqrt(prod(grid.N_mesh(grid.x_modes))));

    % Compute time step from combined velocity and field terms (CFL condition)
    dt = cfg.time.CFL/(grid.vmax/grid.h_mesh(grid.x_modes(1))+grid.vmax/grid.h_mesh(grid.x_modes(2))+E1_aver/grid.h_mesh(grid.v_modes(1))+E2_aver/grid.h_mesh(grid.v_modes(2)));

    if state.t + dt >= cfg.time.T && ~cfg.time.T_modi
        dt = cfg.time.T - state.t;
        flag = true;
        cfg.time.T_modi = true;
    elseif state.t + dt >= cfg.time.T && cfg.time.T_modi
        dt = cfg.time.T - state.t;
    end

    t_new = state.t + dt;

end