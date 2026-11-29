% =========================================================================
% Driver script: 2D2V Vlasov-Poisson equation (SLAR + LoMaC-BDF, HT format)
%
% Solves the 2D-in-x, 2D-in-v Vlasov-Poisson system:
%   df/dt + v . grad_x f + E(x,t) . grad_v f = 0
%   E = -grad phi,   -Delta phi = rho - 1   (rho = int f dv)
%   Phase space: f(x, vx, y, vy)
%
% Method:
%   - Transport step: third-order RKEI-SLAR with HTACA remapping
%   - Macroscopic update: one DIRK2 startup step, then variable-step BDF2
%   - Low-rank representation: f stored in hierarchical Tucker (HT) format
%     via HTACA; dimension tree groups (x, vx) and (y, vy) as two subtrees
%   - Conservation fix: LoMaC-BDF enforces local macroscopic conservation
%     after each transport step
%
% Test modes (test_.type_num):
%   1 -- Single time evolution (only mode currently supported)
%
% Physical benchmarks (cfg.prob_num):
%   1 -- Four-stream instability
%   2 -- Bump-on-tail instability
% =========================================================================

% Add paths
setup_paths();
clear all

test_.type_num = 1;   % Specify the type of test
                      % test_.type_num = 1 -- single (one time simulation)
test_ = test_default(test_);
% Output control
test_.out_dir   = "Output_files";     % root directory for all outputs
test_.save_data = true;               % save results to disk
test_.plot_fig  = true;               % generate plots
test_.verbose   = true;               % print runtime information
validate_test(test_);

cfg.prob_num  = 1;       % Define the problem type 
                         % cfg.prob_num = 1 -- four-stream instability
                         % cfg.prob_num = 2 -- bump on tail

cfg.time.scheme_num = 2; % Determine the temporal scheme
                         % cfg.time.scheme_num = 1 -- BDF1 (Backward Euler)
                         % cfg.time.scheme_num = 2 -- BDF2
                         % cfg.time.scheme_num = 3 -- BDF3
cfg = init_cfg(cfg,test_);

if test_.type_num == 1 % single time evolution

    % === Simulation settings ===
    % cfg.time.T is 40 for four-stream and 30 for bump-on-tail (init_cfg).
    cfg.time.CFL     = 5.;                       % CFL number
    grid.n_ghost     = ceil(cfg.time.CFL) + 10;  % Number of ghost cells for interpolation
    grid.N_mesh      = 128*ones(1,4);            % Grid size in all 4 dimensions [Nx Nvx Ny Nvy] 
                                                 % (the order can change if you modify x_modes and v_modes)

    grid.x_modes = [1 3];                    % Vector of mode indices corresponding to spatial dimensions
    grid.v_modes = [2 4];                    % Vector of mode indices corresponding to velocity dimensions

    % === Construct physical grid, FFT frequencies, domain info ===
    grid = set_spatial_grid_info_4d(cfg, grid);

    % === Construct 4D dimension tree for f(x,v) ===
    % Must use ht.make_tree to generate a valid full tree structure.
    %
    % The tree is defined by the 'children' array:
    %   - children(i,:) = [l, r] means node i has left child l and right child r.
    %   - children(i,:) = [0, 0] means node i is a leaf node (i.e., corresponds to a physical dimension).
    %
    % The physical dimensions are mapped to leaf node indices by 'dim2ind'
    %
    % We enforce the root node index to be 1 in order to use the ht_toolbox
    children = [2, 3; 
                4, 5; 
                6, 7; 
                0, 0; 
                0, 0; 
                0, 0; 
                0, 0];
    dim2ind  = [4, 5, 6, 7];
    % The tree structure we use (binary, full, 7 nodes):
    %                (1)
    %              /     \
    %           (2)       (3)
    %          /  \       /  \
    %       (4)  (5)     (6)  (7)
    %        |    |       |    |
    %        x    vx      y    vy
    % ht.make_tree add additional fields to the tree structure for
    % convenience
    cfg.ht.tree_4d = ht.make_tree(children,dim2ind,grid.N_mesh); 
    children = [2, 3; 
                0, 0; 
                4, 5; 
                0, 0; 
                0, 0];
    dim2ind  = [2, 4, 5];
    cfg.ht.tree_3d = ht.make_tree(children,dim2ind,[prod(grid.N_mesh(grid.x_modes)) grid.N_mesh(grid.v_modes(1)) grid.N_mesh(grid.v_modes(2))]); 
    % === Construct 2D tree for charge density (automatically inferred) ===
    % The 4d tree and v_modes might change. Hence, we use compute_rho.m to
    % specify the corresponding 2d tree automatically
    ht_test        = ht.ones(cfg.ht.tree_4d);
    rho_test       = compute_rho(grid,ht_test);
    cfg.ht.tree_2d = rho_test.tree;

    % === Set HTACA truncation and rank settings ===
    %cfg.ht.tol_ratio    = 0.1;
    if cfg.prob_num ~= 1
        cfg.trunc.min_rank    = ht.get_default_min_rank(cfg.ht.tree_4d);
        cfg.trunc.max_rank    = ht.get_default_max_rank(cfg.ht.tree_4d);
        cfg.trunc.min_rank_2d = ht.get_default_min_rank(cfg.ht.tree_2d);
        cfg.trunc.max_rank_2d = ht.get_default_max_rank(cfg.ht.tree_2d);
    else
        cfg.trunc.min_rank    = [1 2 2 5 5 5 5];
        cfg.trunc.max_rank    = ht.get_default_max_rank(cfg.ht.tree_4d);
        cfg.trunc.min_rank_2d = [1 3 3];
        cfg.trunc.max_rank_2d = ht.get_default_max_rank(cfg.ht.tree_2d);
    end

    % === Initialize-value condition and allocation ===
    state0 = initial_condition_4d(cfg, grid);
    diag   = init_diag(test_,cfg,grid,state0); 
    diag   = record_diag(test_, diag, grid, state0);

    %
    k = cfg.time.BDF_order;   % 1 / 2 / 3
    m = k + 1;
    hist = state_hist_init(m, state0);

    % === Time-stepping loop ===    
    n = state_hist_idx(hist,0); % index of the current state (hist.buf(n) is the current state)
    k_startup = 1;
    while hist.buf(n).t < cfg.time.T
        % Compute time step size and figure time
        [dt, t_new] = set_dt(cfg,grid,hist.buf(n));

        % Run the SLAR method for one time step
        % SLAR update
        if k_startup <= cfg.time.BDF_order - 1
            if cfg.time.BDF_order == 2
                hist = SLAR_LoMaC_DIRK2_4d(cfg,grid,hist,t_new);
            else
                hist = SLAR_LoMaC_DIRK3_4d(cfg,grid,hist,t_new);
            end
            k_startup = k_startup + 1;
        else
            hist = SLAR_LoMaC_BDF_4d(cfg,grid,hist,t_new);
        end

        n = state_hist_idx(hist,0);

        % Update diag
        diag   = record_diag(test_, diag, grid, hist.buf(n));

        % Display progress
        if test_.verbose
            disp(['t = ' num2str(hist.buf(n).t) ', r = ['  num2str(hist.buf(n).f_ht.rank) '], ', 'wall time =' num2str(hist.buf(n).wall_time)]);
        end
    end    

end

run_dir = "";
if test_.save_data || test_.plot_fig
    run_dir = prepare_output_dir(test_, cfg, grid);  % creates dir if needed
end

if test_.save_data
    save(fullfile(run_dir, cfg.prob_name+"_result.mat"), "test_","cfg", "grid", "diag", "hist");
end

if test_.plot_fig
    if test_.save_data
        plot_fig(run_dir, test_, cfg, grid, diag, hist);
    else
        plot_fig_nosave(test_, cfg, grid, diag, hist);
    end
end


