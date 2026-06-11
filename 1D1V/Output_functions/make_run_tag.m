function tag = make_run_tag(cfg, grid, test_)
%MAKE_RUN_TAG Create a short unique tag for this run (for folder/file naming)

Nx = grid.N_mesh(1); Nv = grid.N_mesh(2);

tag = sprintf('%s_%s_N%dx%d', ...
              cfg.prob_name, cfg.time.scheme_name, Nx, Nv);

if test_.type_num == 1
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

% truncation tolerance
tol = [];
if isfield(cfg, "trunc") && isfield(cfg.trunc, "tol_rel")
    tol = cfg.trunc.tol_rel;
elseif isfield(cfg, "tol_rel")
    tol = cfg.tol_rel;
end
if ~isempty(tol)
    tag = tag + sprintf("_tol%.0e", tol);
end
if ~isempty(cfg.trunc.ACASVDratio)
    tag = tag + sprintf("_ACA2SVDratio%.0e",cfg.trunc.ACASVDratio);
end

% JFNK tolerance
tag = tag + sprintf("_JFNKtol%.0e", cfg.JFNK.opt.ftol);

%tag = sprintf("%s_%s", tag, test_.name);

tag = regexprep(tag, 'e\+0*', 'e');   % e+00 -> e
tag = regexprep(tag, 'e\-0*', 'e-');  % e-04 -> e-4

end