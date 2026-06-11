function diag  = init_diag(test_,cfg,grid,state)

if test_.type_num == 1
    diag = struct();

    E1_aver = real(norm(state.E_field{1})/sqrt(prod(grid.N_mesh(grid.x_modes))));
    E2_aver = real(norm(state.E_field{2})/sqrt(prod(grid.N_mesh(grid.x_modes))));

    % Compute time step from combined velocity and field terms (CFL condition)
    dt_est = cfg.time.CFL/(grid.vmax/grid.h_mesh(grid.x_modes(1))+grid.vmax/grid.h_mesh(grid.x_modes(2))+E1_aver/grid.h_mesh(grid.v_modes(1))+E2_aver/grid.h_mesh(grid.v_modes(2)));
    
    max_steps = ceil(cfg.time.T / dt_est) + 5;  % estimate a upper bound
    diag.cap        = max_steps;
    diag.t          = zeros(max_steps,1);
    diag.mass       = zeros(max_steps,1);
    diag.momentum   = zeros(max_steps,2);
    diag.energy     = zeros(max_steps,1);
    diag.E_energy   = zeros(max_steps,1);
    diag.rank_ht    = zeros(max_steps,7);
    diag.rank_htaca = zeros(max_steps,7);
    diag.compress   = zeros(max_steps,1);
    diag.newton     = zeros(max_steps,1); 
    diag.krylov     = zeros(max_steps,1);
    diag.JFNK_conv  = zeros(max_steps,1);
    diag.wall_time  = zeros(max_steps,1);
    
    diag.k = 0;  % current number of steps written in
end

end