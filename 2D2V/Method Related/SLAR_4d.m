function state_new = SLAR_4d(cfg,grid,state,t_new)
%SLAR_4D Run one time step of the semi-Lagrangian adaptive-rank (SLAR) method 
%for the 2D2V Vlasov–Poisson (VP) system using a 3-stage 3rd-order RKEI scheme.
%
%   This function implement a 3rd-order Runge-Kutta Exponential Integrator
%   (RKEI), which has three stages, for the nonlinear time integration of 
%   the VP system. Each stage freezes the "velocity field" of the VP
%   system, reduces the PDE to a linear advection equation. Each of the 
%   linear advection is solved by the SLAR method combining a local 
%   non-splitting semi-Lagrangian method (as a function handle) with the 
%   HTACA method.

    dt = t_new - state.t;

    % Stage 1
    % Assemble the fixed electric field according to the Butcher table
    E_field_in = cellfun(@(x) 1./3*x,state.E_field,'UniformOutput',false);
    % Assemble the local semi-Lagrangian solver as a function handle
    fnc    = @(i,j,p,q) sl_local_2d2v(i,j,p,q,state.f_ht,state.f_cor,E_field_in,grid,dt,1./3);
    % Apply HTACA to construct the intermediate solution in HT format
    f_ht_2 = ht.HTACA(fnc,cfg.ht.tree_4d,cfg.trunc.base_rel_ep,cfg.trunc.tol_ratio,cfg.trunc.min_rank,cfg.trunc.max_rank);

    % Stage 2
    % Construct new intermediate electric field in HT format from f_ht_2
    rho        = compute_rho_full(grid,f_ht_2);
    E_field_2  = get_E_field_full_FFT(grid,rho);
    % Assemble the fixed electric field according to the Butcher table
    E_field_in = cellfun(@(x) 2./3*x,E_field_2,'UniformOutput',false);
    % Assemble the local semi-Lagrangian solver as a function handle and
    % run HTACA
    fnc    = @(i,j,p,q) sl_local_2d2v(i,j,p,q,state.f_ht,state.f_cor,E_field_in,grid,dt,2./3);
    [f_ht_3, pivot_index] = ht.HTACA(fnc,cfg.ht.tree_4d,cfg.trunc.base_rel_ep,cfg.trunc.tol_ratio,cfg.trunc.min_rank,cfg.trunc.max_rank);

    % Stage 3
    % Construct new intermediate electric field in HT format from f_ht_3
    rho           = compute_rho_full(grid,f_ht_3);
    E_field_3     = get_E_field_full_FFT(grid,rho);
    % Assemble the fixed electric field according to the Butcher table
    E_field_in{1} = -1./12*state.E_field{1}+3./4*E_field_3{1};
    E_field_in{2} = -1./12*state.E_field{2}+3./4*E_field_3{2};
    % Assemble the local semi-Lagrangian solver as a function handle and
    % run HTACA
    fnc            = @(i,j,p,q) sl_local_2d2v(i,j,p,q,f_ht_2,[],E_field_in,grid,dt,2./3);
    [state_new.f_ht,state_new.pivot_index] = ht.HTACA(fnc,cfg.ht.tree_4d,cfg.trunc.base_rel_ep,cfg.trunc.tol_ratio,cfg.trunc.min_rank,cfg.trunc.max_rank);

    % Compute the charge density of the initial distribution and get the
    % electric field via the low-rank fft method
    rho               = compute_rho_full(grid,state_new.f_ht);
    current           = compute_current_density(grid,state_new.f_ht);
    K                 = compute_kinetic_energy_density(grid,state_new.f_ht);
    state_new.E_field = get_E_field_full_FFT(grid,rho);

    state_new.U   = zeros(4*grid.NxNy,1);
    state_new.U(1:grid.NxNy)               = rho(:);
    state_new.U(grid.NxNy+1:2*grid.NxNy)   = current{1}(:);
    state_new.U(2*grid.NxNy+1:3*grid.NxNy) = current{2}(:);
    state_new.U(3*grid.NxNy+1:4*grid.NxNy)   = K(:) + 0.5*(state_new.E_field{1}(:)).^2 + 0.5*(state_new.E_field{2}(:)).^2;

    proj_info   = lomac_orthog_basis(cfg,grid,state_new.f_ht);
    rho_cor     = zeros(grid.NxNy,1);
    J_cor{1}    = zeros(grid.NxNy,1);
    J_cor{2}    = zeros(grid.NxNy,1);
    K_cor       = zeros(grid.NxNy,1);
    state_new.f_cor = get_f1_ht(cfg,grid,rho_cor,J_cor,K_cor,proj_info);
    
    %
    state_new.corrected = false;

    %
    state_new.t = t_new;

    %
    state_new.JFNK.iter = [1];
    state_new.JFNK.converged_id = 0;

end