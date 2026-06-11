function tag = make_run_tag(cfg, grid, test_)
%MAKE_RUN_TAG Create a short unique tag for this run (for folder/file naming)

% basic tags: test problem and grid setting tags
Nx = grid.N_mesh(1); Nv = grid.N_mesh(2);

tag = sprintf("prob%d_N%dx%d", cfg.prob_num, Nx, Nv);

% CFL number tag
if isfield(cfg, "time") && isfield(cfg.time, "CFL")
    tag = tag + sprintf("_CFL%g", cfg.time.CFL);
elseif isfield(cfg, "CFL")
    tag = tag + sprintf("_CFL%g", cfg.CFL);
end

% truncation tolerance tag
tol = [];
if isfield(cfg, "trunc") && isfield(cfg.trunc, "tol_rel")
    tol = cfg.trunc.tol_rel;
elseif isfield(cfg, "tol_rel")
    tol = cfg.tol_rel;
end
if ~isempty(tol)
    tag = tag + sprintf("_tol%.0e", tol);
end

% test type tag
tag = sprintf("%s_type%d", tag, test_.type_num);

end
