function hist = SLAR_LoMaC_DIRK2_4d(cfg,grid,hist,t_new)
% One Alexander SDIRK2 startup step before variable-step BDF2.
    n = state_hist_idx(hist,0);
    step_clock = tic;
    state_new = SLAR_DIRK2_4d(cfg,grid,hist.buf(n),t_new);
    state_new.wall_time = toc(step_clock);
    hist = state_hist_push(hist,state_new);
end
