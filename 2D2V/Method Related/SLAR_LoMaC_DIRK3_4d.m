function hist = SLAR_LoMaC_DIRK3_4d(cfg,grid,hist,t_new)

    n    = state_hist_idx(hist,0);

    tic;
    state_new = SLAR_DIRK3_4d(cfg,grid,hist.buf(n),t_new);
    state_new.wall_time = 0;
    hist = state_hist_push(hist,state_new);
    
    n    = state_hist_idx(hist,0);
    hist.buf(n).wall_time = toc;

end
