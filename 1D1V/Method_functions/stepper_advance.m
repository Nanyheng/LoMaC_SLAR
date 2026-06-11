function [hist, state_new] = stepper_advance(hist, grid, cfg, dt)
    k = cfg.time.BDF_order;        % 1/2/3
    p = min(k, hist.size);         % auto-startup order

    % 1) assemble time nodes: [t_{n+1}, t_n, t_{n-1}, ...]
    t0 = state_hist_get(hist,0).t;
    t_new = t0 + dt;
    tau = zeros(p+1,1);
    tau(1) = t_new;
    for j = 1:p
        tau(j+1) = state_hist_get(hist, j-1).t;  % t_n, t_{n-1}, ...
    end

    % 2) compute variable-step BDF weights w for first derivative at tau(1)
    %    such that y'(t_new) ≈ sum_{j=0}^p w(j+1)*y_{n+1-j}
    w = fdweights_first_derivative(tau);  % length p+1

    % 3) build implicit equation:
    %    w0*y_new + sum_{j=1}^p wj*y_old(j) = F(t_new, y_new)
    old = cell(p,1);
    for j = 1:p
        old{j} = state_hist_get(hist, j-1);  % state at n, n-1, ...
    end

    state_new = solve_bdf_step(w, t_new, old, grid, cfg);  % your nonlinear/linear solver

    % 4) push into ring buffer
    hist = state_hist_push(hist, state_new);
end
