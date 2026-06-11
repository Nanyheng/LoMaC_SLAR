function [dt, t_new] = set_dt(cfg, grid, state)

    % Compute candidate time step from CFL condition
    dt = cfg.time.CFL / (grid.vmax/grid.h_mesh(1) + max(abs(state.E)) / grid.h_mesh(2));

    % Adjust if final time would be exceeded
    if state.t + dt > cfg.time.T
        dt = cfg.time.T - state.t;
    end

    % Updated time
    t_new = state.t + dt;
end
