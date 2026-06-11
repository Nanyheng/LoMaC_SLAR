function state = initial_condition(cfg, grid)

    state = struct();

    switch cfg.prob_num
        % Different cases for different cfg.prob_numlems
        case 1
            % Weak landau damping
            a  = 0.01;
            data = @(i,j) initial_distribution_LD(i,j,grid.x,grid.v,a);
        case 2
            % Strong landau damping
            a  = 0.5;
            data = @(i,j) initial_distribution_LD(i,j,grid.x,grid.v,a);
        case 3
            % Two-stream instability
            data = @(i,j) initial_distribution_TSI(i,j,grid.x,grid.v);
        case 4
            % Bump-on-tail instability
            data = @(i,j) initial_distribution_BOT(i,j,grid.x,grid.v);
        otherwise
            error('Invalid cfg.prob_numlem number');
    end

    % Compute initial SVD solution by the ACA-SVD method
    opt.tol_rel  = 1e-12;
    opt.min_rank = 1;
    opt.max_rank = min(grid.N_mesh);
    opt.sample_size = 9;
    opt.ACASVDratio = 1;
    state.f = aca_svd_matrix(data,grid.N_mesh,opt);

    % Compute the charge conservative quantity array and electric field from the SVD solution 
    [state.U, state.E] = get_U_and_E_from_state(grid,state.f.U,state.f.S,state.f.V);

    %
    state.corrected = true; % Determine if the kinetic distribution is corrected

    %
    state.t = 0;

    %
    state.JFNK.iter = [1];
    state.JFNK.converged_id = 1;

end

function f_val = initial_distribution_LD(i,j,x,v,a)

    f_val = 1/sqrt(2*pi)*(1+ a*cos(0.5*x(i))).*exp(-v(j).^2/2);

end

function f_val = initial_distribution_TSI(i,j,x,v)

    a1 = 1; b1 = 2.4; eps1 = 1e-3;
    f_val = 1/(2*sqrt(2*pi))*(1+ eps1*cos(0.2*x(i))).* ( exp(-((v(j)-b1)/(a1*sqrt(2))).^2) + exp(-((v(j)+b1)/(a1*sqrt(2))).^2) );

end

function f_val = initial_distribution_BOT(i,j,x,v)

    b1 = 9/(10*sqrt(2*pi)); b2 = 2/(10*sqrt(2*pi));
    us = 4.5; vt = 0.5;
    a = 0.04;
    f_val = (1+ a*cos(0.3*x(i))).*(b1*exp(-v(j).^2/2) + b2*exp(-(v(j)-us).^2/(2*vt)));

end

