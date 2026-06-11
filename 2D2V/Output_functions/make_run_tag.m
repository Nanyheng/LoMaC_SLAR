function tag = make_run_tag(cfg, grid, test_)
%MAKE_RUN_TAG Create a short unique tag for this run (for folder/file naming)

Nx = grid.N_mesh(1); Nv = grid.N_mesh(2);

tag = sprintf('%s_%s_N%dx%d', ...
              cfg.prob_name, cfg.time.scheme_name, Nx, Nv);

if test_.type_num == 1 || test_.type_num == 2
    if isfield(cfg, "time") && isfield(cfg.time, "CFL")
        tag = tag + sprintf("_CFL%g", cfg.time.CFL);
    elseif isfield(cfg, "CFL")
        tag = tag + sprintf("_CFL%g", cfg.CFL);
    end
elseif test_.type_num == 3
    if isfield(test_, "CFL_min") && isfield(test_, "CFL_max")
        tag = tag + sprintf("_CFL%gto%g", test_.CFL_min, test_.CFL_max);
    end
end

tag = tag + sprintf("_finaltime%g", cfg.time.T);

% truncation tolerance
tol = [];
if isfield(cfg, "trunc") && isfield(cfg.trunc, "base_rel_ep")
    tol = cfg.trunc.base_rel_ep;
elseif isfield(cfg, "tol_rel")
    tol = cfg.tol_rel;
end
if ~isempty(tol)
    tag = tag + sprintf("_tol%.0e", tol);
end
if ~isempty(cfg.trunc.tol_ratio)
    tag = tag + sprintf("_tolratio%.0e",cfg.trunc.tol_ratio);
end

% JFNK tolerance
tag = tag + sprintf("_JFNKtol%.0e", cfg.JFNK.opt.ftol);

%tag = sprintf("%s_%s", tag, test_.name);

tag = regexprep(tag, 'e\+0*', 'e');   % e+00 -> e
tag = regexprep(tag, 'e\-0*', 'e-');  % e-04 -> e-4

end