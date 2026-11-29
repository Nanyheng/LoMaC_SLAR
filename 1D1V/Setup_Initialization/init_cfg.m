function cfg = init_cfg(cfg, test_)
%INIT_CFG  Initialize solver/model configuration for a given problem & test type

% Specify the name of the current benchmark problem      
if cfg.prob_num == 1
    cfg.prob_name = "WLD";
elseif cfg.prob_num == 2
    cfg.prob_name = "SLD";
elseif cfg.prob_num == 3
    cfg.prob_name = "TSI";
elseif cfg.prob_num == 4
    cfg.prob_name = "BOT";
end

% Specify the name and the order of the temporal scheme
if cfg.time.scheme_num == 1
    cfg.time.scheme_name = "BE";
    cfg.time.BDF_order   = 1; 
elseif cfg.time.scheme_num == 2
    cfg.time.scheme_name = "BDF2";
    cfg.time.BDF_order   = 2; 
elseif cfg.time.scheme_num == 3
    cfg.time.scheme_name = "BDF3";
    cfg.time.BDF_order   = 3; 
end

% SA DIRK3
cfg.time.DIRK3.A = zeros(3,3);
cfg.time.DIRK3.c = zeros(3,1);
beta            = Newton_(1./3);
eta             = 0.5*(1+beta);
cfg.time.DIRK3.A(1,1) = beta;
cfg.time.DIRK3.A(2,2) = beta;
cfg.time.DIRK3.A(2,1) = eta - beta;
cfg.time.DIRK3.A(3,1) = -0.25*(6*beta^2 - 16*beta + 1);
cfg.time.DIRK3.A(3,2) =  0.25*(6*beta^2 - 20*beta + 5);
cfg.time.DIRK3.A(3,3) = beta;
cfg.time.DIRK3.c(1)   = beta;
cfg.time.DIRK3.c(2)   = eta;
cfg.time.DIRK3.c(3)   = 1;

% Alexander SDIRK2: two stages, second order, L-stable, stiffly accurate.
% gamma = 1 - 1/sqrt(2) selects the second-order root with stages in [0,1].
% Stiffly accurate means the last row of A equals b, so the update uses the
% same stage-2 state that is already solved for; c(2) = 1 places stage 2 at t_new.
g               = 1 - 1/sqrt(2);
cfg.time.DIRK2.A = zeros(2,2);
cfg.time.DIRK2.c = zeros(2,1);
cfg.time.DIRK2.A(1,1) = g;
cfg.time.DIRK2.A(2,1) = 1 - g;
cfg.time.DIRK2.A(2,2) = g;
cfg.time.DIRK2.c(1)   = g;
cfg.time.DIRK2.c(2)   = 1;

% --- common defaults (applies to most tests) ---
cfg.time.CFL    = 1;
cfg.time.T      = 5;

if cfg.prob_num == 1
    cfg.trunc.tol_rel     = 1e-5;
else
    cfg.trunc.tol_rel     = 1e-4;
end
cfg.trunc.ACASVDratio = 0.1;
cfg.trunc.min_rank    = 1;
cfg.trunc.max_rank    = inf;
cfg.trunc.sample_size = 9;

% Set a part of parameters for JFNK method
cfg.JFNK.opt.krylov_solver = 'gmres';
cfg.JFNK.opt.ftol          = 1e-10;
cfg.JFNK.opt.xtol          = 1e-10;
cfg.JFNK.opt.linesearch    = 'backtracking';

% cfg.JFNK.opt.krylov_opts.tol = 1e-6;

% --- overrides by test type ---
switch test_.type_num
    case {1, 3}  % single run / single run with movie
        cfg.time.CFL = 5;
        cfg.time.T   = 40;
    case {2}
        
    otherwise
        error('cfg_default:UnsupportedTestType', ...
              'Unsupported test_.type_num = %d', test_.type_num);
end

end


function a_ii = Newton_(a0)

f = @(x) x^3 -3*x^2 + 1.5*x - 1./6;
df = @(x) 3*x^2 - 6*x + 1.5;
a_ii = 0;
while 1
    a_ii = a0 - f(a0)/df(a0);
    if abs(a_ii - a0) < 1e-15
        break
    end
    a0   = a_ii;
end
end