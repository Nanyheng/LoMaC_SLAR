% =========================================================================
% Driver script: 1D1V Vlasov-Poisson equation (SLAR + LoMaC-BDF)
%
% Solves the 1D-in-x, 1D-in-v Vlasov-Poisson system:
%   df/dt + v * df/dx + E(x,t) * df/dv = 0
%   E = -d phi/dx,   -d^2 phi/dx^2 = rho - 1   (rho = int f dv)
%
% Method:
%   - Transport step: third-order RKEI with ACA remapping (SLAR)
%   - Macroscopic update: one DIRK2 startup step, then variable-step BDF2
%   - Low-rank representation: f(x,v) stored in SVD format via ACA-SVD
%   - Conservation fix: LoMaC-BDF enforces local macroscopic conservation
%     (mass, momentum, energy) after each transport step
%
% Test modes (test_.type_num):
%   1 -- Single time evolution
%   2 -- Temporal order convergence test (vs. precomputed reference solutions)
%   3 -- Single simulation with periodic figure/GIF output
%
% Physical benchmarks (cfg.prob_num):
%   1 -- Weak Landau damping
%   2 -- Strong Landau damping
%   3 -- Two-stream instability
%   4 -- Bump-on-tail instability
% =========================================================================

% Add paths
addpath('Method_functions');
addpath('Setup_Initialization');
addpath('Output_functions');

clear all          % Clear all variables from the workspace 
close all

test_.type_num = 1;   % Specify the type of test
                      % test_.type_num = 1 -- single (one time simulation)
                      %                  2 -- temporal order test
                      %                  3 -- single with movie (gif)
test_ = test_default(test_);
% Output control
test_.out_dir   = "Output_files";     % root directory for all outputs
test_.save_data = true;         % save results to disk
test_.plot_fig  = true;         % generate plots
test_.verbose   = true;         % print runtime information
validate_test(test_);

cfg.prob_num  = 3;       % Define the problem type 
                         % cfg.prob_num = 1 -- weak Landau damping
                         % cfg.prob_num = 2 -- strong Landau damping
                         % cfg.prob_num = 3 -- two stream instability
                         % cfg.prob_num = 4 -- bump-on-tail instability
cfg.time.scheme_num = 2; % Determine the macroscopic temporal scheme
                         % cfg.time.scheme_num = 1 -- BDF1 (Backward Euler)
                         % cfg.time.scheme_num = 2 -- BDF2
                         % cfg.time.scheme_num = 3 -- BDF3
if test_.type_num == 2, cfg.prob_num = 2; end % SLD reference solutions
cfg = init_cfg(cfg,test_);

if test_.type_num == 1
    cfg.time.T   = 40; % Final time
    cfg.time.CFL = 5;  % CFL number
    grid.n_ghost = ceil(cfg.time.CFL) + 20; % Number of ghost cells
    grid.N_mesh  = [256 256];  % Grid size in x and v directions [Nx Nv] 
    if cfg.prob_num == 4
        cfg.time.T = 400;
        grid.N_mesh = [768 256]; % Three-period BOT, same cell size as before
    end
    grid         = set_spatial_grid_info(cfg, grid); % Set basic spatial grid information
    
    % Initial-value condition and allocation
    state0 = initial_condition(cfg, grid);
    diag   = init_diag(test_,cfg,grid,state0); 
    diag   = record_diag(diag, grid, state0);

    % Set max rank for ACA-SVD
    % cfg.trunc.tol_rel  = 1e-12;
    cfg.trunc.max_rank = min(grid.N_mesh);
    if cfg.prob_num == 3
        cfg.trunc.min_rank = 3;
    end

    %
    k = cfg.time.BDF_order;   % 1 / 2 / 3
    m = k + 1;
    hist = state_hist_init(m, state0);

    n = state_hist_idx(hist,0); % index of the current state (hist.buf(n) is the current state)
    for startup_step = 1:(cfg.time.BDF_order-1)
        [dt, t_new] = set_dt(cfg,grid,hist.buf(n));
        if hist.buf(n).t >= cfg.time.T, break; end
        % Macroscopic startup, retaining the RKEI3 kinetic predictor
        if cfg.time.BDF_order == 2
            state_new = SLAR_DIRK2_2d(cfg,grid,hist.buf(n),t_new);
        else
            state_new = SLAR_DIRK3_2d(cfg,grid,hist.buf(n),t_new);
        end
        hist = state_hist_push(hist,state_new);
        n    = state_hist_idx(hist,0);
        diag = record_diag(diag,grid,hist.buf(n));

        if test_.verbose
            disp(['t = ' num2str(hist.buf(n).t) ', r_SVD = '  num2str(hist.buf(n).f.r_SVD) ', r_CUR = ' num2str(hist.buf(n).f.r_ACA)]);
        end
    end
    while hist.buf(n).t < cfg.time.T
        [dt, t_new] = set_dt(cfg,grid,hist.buf(n));
        % SLAR update
        state_new = SLAR_2d(cfg,grid,hist.buf(n),t_new);
        hist = state_hist_push(hist,state_new);
        n    = state_hist_idx(hist,0);

        hist = lomac_BDF(cfg,grid,hist);

        % Update diag
        diag   = record_diag(diag, grid, hist.buf(n));

        if test_.verbose
            disp(['t = ' num2str(hist.buf(n).t) ', r_SVD = '  num2str(hist.buf(n).f.r_SVD) ', r_CUR = ' num2str(hist.buf(n).f.r_ACA)]);
        end
    end

elseif test_.type_num == 2
    % Read reference solutions for the strong Landau damping problem
    f_ref{1} = textread('u_ref_2_16_cell_center.txt','%f');
    f_ref{2} = textread('u_ref_2_32_cell_center.txt','%f');
    f_ref{3} = textread('u_ref_2_64_cell_center.txt','%f');
    f_ref{4} = textread('u_ref_2_128_cell_center.txt','%f');
    f_ref{5} = textread('u_ref_2_256_cell_center.txt','%f');

    diag   = init_diag(test_,cfg);

    test_.CFL_min = 1.; test_.CFL_max = 100.;
    dist_ = (log(test_.CFL_max) - log(test_.CFL_min))/log(10.)/(test_.CFL_sample_size+1-2);
    for k_space = 1: test_.grid_size_num
        for k_CFL = 2: test_.CFL_sample_size+1
            cfg.time.CFL = 10^(log(1.)/log(10.) + (k_CFL-2)*dist_);
            cfg.time.T       = 5; % Final time
            grid.n_ghost = ceil(cfg.time.CFL) + 20; % Number of ghost cells
            grid.N_mesh  = test_.grid_size(k_space,:);  % Grid size in x and v directions [Nx Nv] 
            grid = set_spatial_grid_info(cfg, grid); % Set basic spatial grid information
            
            % Initial-value condition and allocation
            state0 = initial_condition(cfg, grid);
        
            % Set max rank for ACA-SVD
            % cfg.trunc.ACASVDratio = 0.5;
            cfg.trunc.max_rank    = min(grid.N_mesh);
        
            %
            k = cfg.time.BDF_order;   % 1 / 2 / 3
            m = k + 1;
            hist = state_hist_init(m, state0);

            newton_his = [];
            krylov_his = [];
            r_SVD_his = [hist.buf(1).f.r_SVD];
            r_ACA_his = [hist.buf(1).f.r_ACA];
        
            n = state_hist_idx(hist,0); % index of the current state (hist.buf(n) is the current state)
            for startup_step = 1:(cfg.time.BDF_order-1)
                [dt, t_new] = set_dt(cfg,grid,hist.buf(n));
                if hist.buf(n).t >= cfg.time.T, break; end
                if cfg.time.BDF_order == 2
                    state_new = SLAR_DIRK2_2d(cfg,grid,hist.buf(n),t_new);
                else
                    state_new = SLAR_DIRK3_2d(cfg,grid,hist.buf(n),t_new);
                end
                hist = state_hist_push(hist,state_new);
                n    = state_hist_idx(hist,0);
        
                newton_his = [newton_his length(hist.buf(n).JFNK.iter)];
                krylov_his = [krylov_his mean(hist.buf(n).JFNK.iter)];

                r_SVD_his = [r_SVD_his hist.buf(n).f.r_SVD];
                r_ACA_his = [r_ACA_his hist.buf(n).f.r_ACA];

                if test_.verbose
                    disp(['t = ' num2str(hist.buf(n).t) ', r_SVD = '  num2str(hist.buf(n).f.r_SVD) ', r_CUR = ' num2str(hist.buf(n).f.r_ACA)]);
                end
            end
            while hist.buf(n).t < cfg.time.T
                [dt, t_new] = set_dt(cfg,grid,hist.buf(n));
                % SLAR update
                state_new = SLAR_2d(cfg,grid,hist.buf(n),t_new);
                hist = state_hist_push(hist,state_new);
                n    = state_hist_idx(hist,0);
        
                hist = lomac_BDF(cfg,grid,hist);

                newton_his = [newton_his length(hist.buf(n).JFNK.iter)];
                krylov_his = [krylov_his mean(hist.buf(n).JFNK.iter)];

                r_SVD_his = [r_SVD_his hist.buf(n).f.r_SVD];
                r_ACA_his = [r_ACA_his hist.buf(n).f.r_ACA];

                if test_.verbose
                    disp(['t = ' num2str(hist.buf(n).t) ', r_SVD = '  num2str(hist.buf(n).f.r_SVD) ', r_CUR = ' num2str(hist.buf(n).f.r_ACA)]);
                end
            end
            f_numerical = full_svd(hist.buf(n).f)';
    
            error = abs(f_numerical(:)-f_ref{test_.ref_index(k_space)}(:));
            diag.error_table(k_CFL-1,1,k_space) = sum(error)/(prod(grid.N_mesh));
            diag.error_table(k_CFL-1,3,k_space) = sqrt(sum(error.^2)/(prod(grid.N_mesh)));
            diag.error_table(k_CFL-1,5,k_space) = max(error);
        
            if k_CFL > 2
                diag.error_table(k_CFL-1,2:2:6,k_space) = log(diag.error_table(k_CFL-1,1:2:5,k_space)/diag.error_table(k_CFL-2,1:2:5,k_space))/log(10^(log(1.)/log(10.) + (k_CFL-2)*dist_)/10^(log(1.)/log(10.) + (k_CFL-3)*dist_));
            end
            diag.CFL(k_CFL-1) = cfg.time.CFL;
    
            diag.rank_SVD_aver(k_CFL-1,k_space) = mean(r_SVD_his);
            diag.rank_ACA_aver(k_CFL-1,k_space) = mean(r_ACA_his);

            diag.newton(k_CFL-1,k_space) = mean(newton_his);
            diag.krylov(k_CFL-1,k_space) = mean(krylov_his);
        end
        diag.L1(:,k_space)   = diag.error_table(:,1,k_space);
        diag.L2(:,k_space)   = diag.error_table(:,3,k_space);
        diag.Linf(:,k_space) = diag.error_table(:,5,k_space);
    end

elseif test_.type_num == 3

    cfg.time.T   = 40; % Final time
    cfg.time.CFL = 5;  % CFL number
    grid.n_ghost = ceil(cfg.time.CFL) + 20; % Number of ghost cells
    grid.N_mesh  = [256 256];  % Grid size in x and v directions [Nx Nv] 
    if cfg.prob_num == 4
        cfg.time.T = 400;
        grid.N_mesh = [768 256]; % Three-period BOT, same cell size as before
    end
    grid = set_spatial_grid_info(cfg, grid); % Set basic spatial grid information
    
    % Initial-value condition and allocation
    state0 = initial_condition(cfg, grid);
    diag   = init_diag(test_,cfg,grid,state0); 
    diag   = record_diag(diag, grid, state0);
    diag_noLoMaC = diag;

    % Set max rank for ACA-SVD
    % cfg.trunc.tol_rel  = 1e-12;
    cfg.trunc.max_rank = min(grid.N_mesh);

    %
    k = cfg.time.BDF_order;   % 1 / 2 / 3
    m = k + 1;
    hist = state_hist_init(m, state0);
    hist_noLoMaC = hist;

    %
    run_dir = prepare_output_dir(test_, cfg, grid);

    fig_count = 1;
    n = state_hist_idx(hist,0); % index of the current state (hist.buf(n) is the current state)
    while hist.buf(n).t < cfg.time.T
        [dt, t_new] = set_dt(cfg,grid,hist.buf(n));
        % Same startup and BDF update as the other test modes.
        is_startup = hist.size < cfg.time.BDF_order;
        if is_startup
            if cfg.time.BDF_order == 2
                state_new = SLAR_DIRK2_2d(cfg,grid,hist.buf(n),t_new);
            else
                state_new = SLAR_DIRK3_2d(cfg,grid,hist.buf(n),t_new);
            end
        else
            state_new = SLAR_2d(cfg,grid,hist.buf(n),t_new);
        end
        hist = state_hist_push(hist,state_new);

        % noLoMaC 
        state_new_noLoMaC = SLAR_2d(cfg,grid,hist_noLoMaC.buf(n),t_new);
        hist_noLoMaC = state_hist_push(hist_noLoMaC,state_new_noLoMaC);
        diag_noLoMaC = record_diag(diag_noLoMaC, grid, state_new_noLoMaC);

        n    = state_hist_idx(hist,0);

        if ~is_startup
            hist = lomac_BDF(cfg,grid,hist);
        end
        state_new = hist.buf(n);

        % Update diag 
        diag   = record_diag(diag, grid, hist.buf(n));

        if mod(diag.k-1,40) == 1
            createFigsForSLCross(test_,cfg,grid,run_dir,state_new,state_new_noLoMaC,diag,diag_noLoMaC,fig_count);
            fig_count = fig_count+1;
        end

        if test_.verbose
            disp(['t = ' num2str(hist.buf(n).t) ', r_SVD = '  num2str(hist.buf(n).f.r_SVD) ', r_CUR = ' num2str(hist.buf(n).f.r_ACA)]);
        end
    end

    createFigsForSLCross(test_,cfg,grid,run_dir,state_new,state_new_noLoMaC,diag,diag_noLoMaC,fig_count);

end

run_dir = "";
if test_.save_data || test_.plot_fig
    run_dir = prepare_output_dir(test_, cfg, grid);  % creates dir if needed
end

if test_.save_data
    save(fullfile(run_dir, "result.mat"), "test_","cfg", "grid", "diag", "hist");
end

if test_.plot_fig
    if test_.save_data
        plot_fig(run_dir, test_, cfg, grid, diag, hist);
    else
        plot_fig_nosave(test_, cfg, grid, diag, hist);
    end
end

