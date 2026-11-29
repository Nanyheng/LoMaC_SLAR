function state = initial_condition_4d(cfg,grid)
%INITIAL_CONDITION_4D Set up the initial conditon for the Vlasov-Poisson
%cfg.prob_numlem and compute corresponding inital macroscopic quanties


    % Set truncation parameters (special setting for initial condition)
    base_rel_eps = 1e-11;
    tol_ratio    = 0.1;
    
    if cfg.prob_num == 1 % Four-stream instability
        % Same logic
        a   = 1e-3;
        v0  = 2.4;
        data = @(i,j,p,q) initial_dis_tsi(i,j,p,q,grid.x,grid.v,grid.x_modes,grid.v_modes,a,v0);
    elseif cfg.prob_num == 2 % Bump-on-tail instability
        a = 0.04;
        data = @(i,j,p,q) initial_dis_bot(i,j,p,q,grid.x,grid.v,grid.x_modes,grid.v_modes,a);
    end

    % Use ht.HTACA to form the initial distribution in HT format
    tic;
    [state.f_ht, state.pivot_index] = ht.HTACA(data,cfg.ht.tree_4d,base_rel_eps,cfg.trunc.tol_ratio,cfg.trunc.min_rank,cfg.trunc.max_rank);

    % Compute the charge density of the initial distribution and get the
    % electric field via the low-rank fft method
    rho           = compute_rho_full(grid,state.f_ht);
    current       = compute_current_density(grid,state.f_ht);
    K             = compute_kinetic_energy_density(grid,state.f_ht);
    state.E_field = get_E_field_full_FFT(grid,rho);
    state.U    = zeros(4*grid.NxNy,1);
    state.U(1:grid.NxNy)               = rho(:);
    state.U(grid.NxNy+1:2*grid.NxNy)   = current{1}(:);
    state.U(2*grid.NxNy+1:3*grid.NxNy) = current{2}(:);
    state.U(3*grid.NxNy+1:4*grid.NxNy) = K(:) + 0.5*(state.E_field{1}(:)).^2 + 0.5*(state.E_field{2}(:)).^2;

    proj_info   = lomac_orthog_basis(cfg,grid,state.f_ht);
    rho_cor     = zeros(grid.NxNy,1);
    J_cor{1}    = zeros(grid.NxNy,1);
    J_cor{2}    = zeros(grid.NxNy,1);
    K_cor       = zeros(grid.NxNy,1);
    state.f_cor = get_f1_ht(cfg,grid,rho_cor,J_cor,K_cor,proj_info);

    %
    state.corrected = true;

    %
    state.t = 0;

    %
    state.JFNK.iter = [1];
    state.JFNK.converged_id = 1;

    state.wall_time = toc;

end

function f_0 = initial_dis_tsi(i,j,p,q,x,v,x_modes,v_modes,a,v0)
%INITIAL_DIS_TSI Function handle for four-stream instability initial condition
%
%   f_0 = initial_dis_tsi(i,j,p,q,x,v,x_modes,v_modes,a,v0)
%
%   f_0 has to be a column vector if i,..n or one of them are vectors
%   reshape(f_0,[],1) if needed;

    coor = {i j p q};

    v1_dis = exp(-0.5*(v{1}(coor{v_modes(1)})+v0).^2) + exp(-0.5*(v{1}(coor{v_modes(1)})-v0).^2);
    v2_dis = exp(-0.5*(v{2}(coor{v_modes(2)})+v0).^2) + exp(-0.5*(v{2}(coor{v_modes(2)})-v0).^2);

    f_0 = 0.125/pi*( 1 + a*(cos(0.2*x{1}(coor{x_modes(1)})) + cos(0.2*x{2}(coor{x_modes(2)})) ) ).*v1_dis.*v2_dis;

end

function f_0 = initial_dis_bot(i,j,p,q,x,v,x_modes,v_modes,a)
%INITIAL_DIS_BOT Function handle for bump-on-tail instability initial condition
%
%   f_0 = initial_dis_tsi(i,j,p,q,x,v,x_modes,v_modes,a,v0)
%
%   f_0 has to be a column vector if i,..n or one of them are vectors
%   reshape(f_0,[],1) if needed;

    coor = {i j p q};

    S_xy = 1 + a*(cos(0.3*x{1}(coor{x_modes(1)})).*cos(0.3*x{2}(coor{x_modes(2)})) );

    v_t = 0.4;
    n_p = 0.85*(1./(2*pi));
    n_b = 0.15*(1./(2*pi*v_t));
    u   = 4.5;
    v_dis1 = n_p*exp(-0.5*(v{1}(coor{v_modes(1)}).^2 + v{2}(coor{v_modes(2)}).^2));
    v_dis2 = n_b*exp(-1/(2*v_t)*( (v{1}(coor{v_modes(1)}) - u).^2 + v{2}(coor{v_modes(2)}).^2));

    f_0 = S_xy.*(v_dis1 + v_dis2);

end
