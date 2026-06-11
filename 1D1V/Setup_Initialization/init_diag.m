function diag  = init_diag(test_,cfg,grid,state)

if test_.type_num == 1 || test_.type_num == 3
    diag = struct();
    
    dt_est = cfg.time.CFL / (grid.vmax/grid.h_mesh(1) + max(abs(state.E)) / grid.h_mesh(2));
    
    max_steps = ceil(cfg.time.T / dt_est) + 5;  % estimate a upper bound
    diag.cap       = max_steps;
    diag.t         = zeros(max_steps,1);
    diag.mass      = zeros(max_steps,1);
    diag.momentum  = zeros(max_steps,1);
    diag.energy    = zeros(max_steps,1);
    diag.E_energy  = zeros(max_steps,1);
    diag.rank_SVD  = zeros(max_steps,1);
    diag.rank_ACA  = zeros(max_steps,1);
    diag.newton    = zeros(max_steps,1); 
    diag.krylov    = zeros(max_steps,1);
    diag.JFNK_conv = zeros(max_steps,1);
    
    diag.k = 0;  % current number of steps written in
elseif test_.type_num == 2
    diag = struct();

    diag.CFL           = zeros(test_.CFL_sample_size,1);
    diag.L1            = zeros(test_.CFL_sample_size,test_.grid_size_num);
    diag.L2            = zeros(test_.CFL_sample_size,test_.grid_size_num);
    diag.Linf          = zeros(test_.CFL_sample_size,test_.grid_size_num);
    diag.error_table   = zeros(test_.CFL_sample_size,4,test_.grid_size_num);
    diag.newton        = zeros(test_.CFL_sample_size,test_.grid_size_num);
    diag.krylov        = zeros(test_.CFL_sample_size,test_.grid_size_num);
    diag.rank_SVD_aver = zeros(test_.CFL_sample_size,test_.grid_size_num);
    diag.rank_ACA_aver = zeros(test_.CFL_sample_size,test_.grid_size_num);
end

end