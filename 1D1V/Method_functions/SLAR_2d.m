function [state_new] = SLAR_2d(cfg,grid,state,t_new)

    dt = t_new - state.t;

    % Stage 1
    % Assemble the fixed electric field according to the Butcher table
    E_field_in = 1./3*state.E;
    % Assemble the local semi-Lagrangian solver as a function handle
    fnc    = @(i,j) sl_local_1d1v(i,j,state.f,E_field_in,grid,dt,1./3);
    % Apply HTACA to construct the intermediate solution in HT format
    f_2 = aca_svd_matrix(fnc, grid.N_mesh, cfg.trunc);

    % Stage 2
    % Construct new intermediate electric field in HT format from f_ht_2
    rho = get_rho_from_SVD(grid,f_2.U,f_2.S,f_2.V);
    E_2 = get_E_field_FFT(grid,rho);
    % Assemble the fixed electric field according to the Butcher table
    E_field_in = 2./3*E_2;
    % Assemble the local semi-Lagrangian solver as a function handle and
    % run HTACA
    fnc = @(i,j) sl_local_1d1v(i,j,state.f,E_field_in,grid,dt,2./3);
    f_3 = aca_svd_matrix(fnc, grid.N_mesh, cfg.trunc);

    % Stage 3
    % Construct new intermediate electric field in HT format from f_ht_3
    rho = get_rho_from_SVD(grid,f_3.U,f_3.S,f_3.V);
    E_3 = get_E_field_FFT(grid,rho);
    % Assemble the fixed electric field according to the Butcher table
    E_field_in = -1./12*state.E + 3./4*E_3;
    % Assemble the local semi-Lagrangian solver as a function handle and
    % run HTACA
    fnc = @(i,j) sl_local_1d1v(i,j,f_2,E_field_in,grid,dt,2./3);
    state_new.f = aca_svd_matrix(fnc, grid.N_mesh, cfg.trunc);

    % Compute the charge density of the initial distribution and get the
    % electric field via the low-rank fft method
    [state_new.U,state_new.E] = get_U_and_E_from_state(grid,state_new.f.U,state_new.f.S,state_new.f.V);
    
    %
    state_new.corrected = false;

    %
    state_new.t = t_new;

    %
    state_new.JFNK.iter = [1];
    state_new.JFNK.converged_id = 0;

end