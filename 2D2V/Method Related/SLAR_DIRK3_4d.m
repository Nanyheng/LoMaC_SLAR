function state_new = SLAR_DIRK3_4d(cfg,grid,state,t_new)

    dt = t_new - state.t;

    Nx = grid.N_mesh(grid.x_modes(1));
    Ny = grid.N_mesh(grid.x_modes(2));
    hx = grid.h_mesh(grid.x_modes(1));
    hy = grid.h_mesh(grid.x_modes(2));
    NxNy = grid.NxNy;

    % Stage 1
    state_1 = SLAR_4d(cfg,grid,state,state.t + dt*cfg.time.DIRK3.c(1));
    proj_info = lomac_orthog_basis(cfg,grid,state_1.f_ht);
    F2 = flux_fstar_minus_f1star(cfg,grid,state_1,proj_info);
    G                   = @(U) remainder_G_stage1_DIRK3(U,state.U,F2,cfg.time.DIRK3.A(1,1));
    [U_new,status,opts] = JacobianFreeNewtonKrylov(G,state_1.U,cfg.JFNK.opt); % JFNK interation
    E_new = get_E_field_full_FFT(grid,reshape(U_new(1:NxNy),Nx,Ny));
    rho_cor  = U_new(1:grid.NxNy) - state_1.U(1:grid.NxNy);
    J_cor{1} = U_new(grid.NxNy+1:2*grid.NxNy) - state_1.U(grid.NxNy+1:2*grid.NxNy);
    J_cor{2} = U_new(2*grid.NxNy+1:3*grid.NxNy) - state_1.U(2*grid.NxNy+1:3*grid.NxNy);
    K_cor    = (U_new(3*grid.NxNy+1:4*grid.NxNy) - 0.5*(E_new{1}(:)).^2 - 0.5*(E_new{2}(:)).^2) - (state_1.U(3*grid.NxNy+1:4*grid.NxNy)  - 0.5*(state_1.E_field{1}(:)).^2 - 0.5*(state_1.E_field{2}(:)).^2);
    state_1.f_cor = get_f1_ht(cfg,grid,rho_cor,J_cor,K_cor,proj_info);
    state_1.U       = U_new;
    state_1.E_field = E_new;
    state_1.corrected = true;
    state_1.JFNK.iter = status.krylov_stats.linear_steps;
    state_1.JFNK.converged_id = status.converged_id;

    [G1, dU1] = remainder_G_stage1_DIRK3(U_new,state.U,F2,cfg.time.DIRK3.A(1,1));

    % Stage 2
    state_2 = SLAR_4d(cfg,grid,state,state.t + dt*cfg.time.DIRK3.c(2));
    proj_info = lomac_orthog_basis(cfg,grid,state_2.f_ht);
    F2 = flux_fstar_minus_f1star(cfg,grid,state_2,proj_info);
    G                   = @(U) remainder_G_stage2_DIRK3(U,state.U,dU1,F2,cfg.time.DIRK3.A(2,1),cfg.time.DIRK3.A(2,2));
    [U_new,status,opts] = JacobianFreeNewtonKrylov(G,state_1.U,cfg.JFNK.opt); % JFNK interation
    E_new = get_E_field_full_FFT(grid,reshape(U_new(1:NxNy),Nx,Ny));
    rho_cor  = U_new(1:grid.NxNy) - state_2.U(1:grid.NxNy);
    J_cor{1} = U_new(grid.NxNy+1:2*grid.NxNy) - state_2.U(grid.NxNy+1:2*grid.NxNy);
    J_cor{2} = U_new(2*grid.NxNy+1:3*grid.NxNy) - state_2.U(2*grid.NxNy+1:3*grid.NxNy);
    K_cor    = (U_new(3*grid.NxNy+1:4*grid.NxNy) - 0.5*(E_new{1}(:)).^2 - 0.5*(E_new{2}(:)).^2) - (state_2.U(3*grid.NxNy+1:4*grid.NxNy)  - 0.5*(state_2.E_field{1}(:)).^2 - 0.5*(state_2.E_field{2}(:)).^2);
    state_2.f_cor = get_f1_ht(cfg,grid,rho_cor,J_cor,K_cor,proj_info);
    state_2.U         = U_new;
    state_2.E_field   = E_new;
    state_2.corrected = true;
    state_2.JFNK.iter = status.krylov_stats.linear_steps;
    state_2.JFNK.converged_id = status.converged_id;

    [G2, dU2] = remainder_G_stage2_DIRK3(U_new,state.U,dU1,F2,cfg.time.DIRK3.A(2,1),cfg.time.DIRK3.A(2,2));

    % Stage 3
    state_new = SLAR_4d(cfg,grid,state,t_new);
    proj_info = lomac_orthog_basis(cfg,grid,state_new.f_ht);
    F2 = flux_fstar_minus_f1star(cfg,grid,state_new,proj_info);
    G                   = @(U) remainder_G_stage3_DIRK3(U,state.U,dU1,dU2,F2,cfg.time.DIRK3.A(3,1),cfg.time.DIRK3.A(3,2),cfg.time.DIRK3.A(3,3));
    [U_new,status,opts] = JacobianFreeNewtonKrylov(G,state_1.U,cfg.JFNK.opt); % JFNK interation
    E_new = get_E_field_full_FFT(grid,reshape(U_new(1:NxNy),Nx,Ny));
    rho_cor  = U_new(1:grid.NxNy) - state_new.U(1:grid.NxNy);
    J_cor{1} = U_new(grid.NxNy+1:2*grid.NxNy) - state_new.U(grid.NxNy+1:2*grid.NxNy);
    J_cor{2} = U_new(2*grid.NxNy+1:3*grid.NxNy) - state_new.U(2*grid.NxNy+1:3*grid.NxNy);
    K_cor    = (U_new(3*grid.NxNy+1:4*grid.NxNy) - 0.5*(E_new{1}(:)).^2 - 0.5*(E_new{2}(:)).^2) - (state_new.U(3*grid.NxNy+1:4*grid.NxNy)  - 0.5*(state_new.E_field{1}(:)).^2 - 0.5*(state_new.E_field{2}(:)).^2);
    state_new.f_cor = get_f1_ht(cfg,grid,rho_cor,J_cor,K_cor,proj_info);
    state_new.U         = U_new;
    state_new.E_field   = E_new;
    state_new.corrected = true;
    state_new.JFNK.iter = status.krylov_stats.linear_steps;
    state_new.JFNK.converged_id = status.converged_id;

    state_new.t = t_new;

    function [G, dU] = remainder_G_stage1_DIRK3(U,Un,F2,a11)
        
        % Flux term
        [E, phi]  = get_E_field_full_FFT(grid,reshape(U(1:NxNy),Nx,Ny));
        F1        = flux_f1M(cfg,grid,U,E,proj_info);
        F         = F1 + F2;

        % 
        J{1}       = reshape(U(NxNy+1:2*NxNy),Nx,Ny);
        J{2}       = reshape(U(2*NxNy+1:3*NxNy),Nx,Ny);
        div_J      = div_f_2d_FFT(J,hx,hy);
        phi_t      = poisson_2d_full_FFT(grid,-div_J);
        grad_phi_t = grad_f_2d_FFT(phi_t,hx,hy);
        extra_flux = cell(1,2);

        extra_flux{1} = phi.*(-grad_phi_t{1} + J{1});
        extra_flux{2} = phi.*(-grad_phi_t{2} + J{2});

        div_extra_flux = div_f_2d_FFT(extra_flux,hx,hy);

        F(3*NxNy+1:end) = F(3*NxNy+1:end) + div_extra_flux(:);
    
        % Source term
        S                            = zeros(4*grid.NxNy,1);
        S(grid.NxNy+1:2*grid.NxNy)   = U(1:grid.NxNy).*E{1}(:);
        S(2*grid.NxNy+1:3*grid.NxNy) = U(1:grid.NxNy).*E{2}(:);

        dU = (-F + S);

        G = U - Un - a11*dt*dU;
    end

    function [G, dU] = remainder_G_stage2_DIRK3(U,Un,dU1,F2,a21,a22)
        
        % Flux term
        [E, phi]  = get_E_field_full_FFT(grid,reshape(U(1:NxNy),Nx,Ny));
        F1        = flux_f1M(cfg,grid,U,E,proj_info);
        F         = F1 + F2;

        % 
        J{1}       = reshape(U(NxNy+1:2*NxNy),Nx,Ny);
        J{2}       = reshape(U(2*NxNy+1:3*NxNy),Nx,Ny);
        div_J      = div_f_2d_FFT(J,hx,hy);
        phi_t      = poisson_2d_full_FFT(grid,-div_J);
        grad_phi_t = grad_f_2d_FFT(phi_t,hx,hy);
        extra_flux = cell(1,2);

        extra_flux{1} = phi.*(-grad_phi_t{1} + J{1});
        extra_flux{2} = phi.*(-grad_phi_t{2} + J{2});

        div_extra_flux = div_f_2d_FFT(extra_flux,hx,hy);

        F(3*NxNy+1:end) = F(3*NxNy+1:end) + div_extra_flux(:);
    
        % Source term
        S                            = zeros(4*grid.NxNy,1);
        S(grid.NxNy+1:2*grid.NxNy)   = U(1:grid.NxNy).*E{1}(:);
        S(2*grid.NxNy+1:3*grid.NxNy) = U(1:grid.NxNy).*E{2}(:);

        dU = (-F + S);

        G = U - Un - a21*dt*dU1 - a22*dt*dU;
    end

    function [G, dU] = remainder_G_stage3_DIRK3(U,Un,dU1,dU2,F2,a31,a32,a33)
        
        % Flux term
        [E, phi]  = get_E_field_full_FFT(grid,reshape(U(1:NxNy),Nx,Ny));
        F1        = flux_f1M(cfg,grid,U,E,proj_info);
        F         = F1 + F2;

        % 
        J{1}       = reshape(U(NxNy+1:2*NxNy),Nx,Ny);
        J{2}       = reshape(U(2*NxNy+1:3*NxNy),Nx,Ny);
        div_J      = div_f_2d_FFT(J,hx,hy);
        phi_t      = poisson_2d_full_FFT(grid,-div_J);
        grad_phi_t = grad_f_2d_FFT(phi_t,hx,hy);
        extra_flux = cell(1,2);

        extra_flux{1} = phi.*(-grad_phi_t{1} + J{1});
        extra_flux{2} = phi.*(-grad_phi_t{2} + J{2});

        div_extra_flux = div_f_2d_FFT(extra_flux,hx,hy);

        F(3*NxNy+1:end) = F(3*NxNy+1:end) + div_extra_flux(:);
    
        % Source term
        S                            = zeros(4*grid.NxNy,1);
        S(grid.NxNy+1:2*grid.NxNy)   = U(1:grid.NxNy).*E{1}(:);
        S(2*grid.NxNy+1:3*grid.NxNy) = U(1:grid.NxNy).*E{2}(:);

        dU = (-F + S);

        G = U - Un - a31*dt*dU1 - a32*dt*dU2 - a33*dt*dU;
    end

end

function [a, b] = BDF_coeff(hist,hist_idx)
% BDF_COEFF compute the coefficients for corresponsing BDF method based on
% the size of hist

% For BDF-k, assume \sum_{l=0}^{k}c_{l}*u^{n+1-l} = dt_{n+1}*f(u^{n+1}).
% Equivalently, this is
% u^{n+1} + \sum_{l=1}^{k}(c_l/c_0)u^{n+1-l} + (-1/c_0)*dt_{n+1}*f(u^{n+1}).
% Here, we take a = [(c_1/c_0) ... (c_k/c_0)] and b = -1/c_0;

    if hist.size == 4 % BDF3
        t = [hist.buf(hist_idx(1)).t, hist.buf(hist_idx(2)).t, hist.buf(hist_idx(3)).t, hist.buf(hist_idx(4)).t];
    
        dt_n = t(1) - t(2); dt_nm1 = t(2) - t(3); dt_nm2 = t(3) - t(4);
    
        c_1 = (-(dt_n+dt_nm1)*(dt_n+dt_nm1+dt_nm2)) / (dt_nm1*(dt_nm1+dt_nm2));
        c_2 = (dt_n^2*(dt_n+dt_nm1+dt_nm2)) / (dt_nm1*dt_nm2*(dt_n+dt_nm1));
        c_3 = (-dt_n^2*(dt_n+dt_nm1)) / (dt_nm2*(dt_nm1+dt_nm2)*(dt_n+dt_nm1+dt_nm2));
        c_0 = -(c_1 + c_2 + c_3);
    
        a = [c_1/c_0, c_2/c_0, c_3/c_0];
        b = -1/c_0;
    
    elseif hist.size == 3 % BDF2
        t = [hist.buf(hist_idx(1)).t, hist.buf(hist_idx(2)).t, hist.buf(hist_idx(3)).t];
    
        r_n = ( t(1) - t(2) ) / ( t(2) - t(3) );
        c_0 = (1+2*r_n)/(1+r_n);
        c_1 = -(1+r_n);
        c_2 = r_n^2/(1+r_n);
    
        a = [c_1/c_0, c_2/c_0];
        b = -1/c_0;
    
    elseif hist.size == 2 % BDF1 (BE)
        t = [hist.buf(hist_idx(1)).t, hist.buf(hist_idx(2)).t];
        a = -1; 
        b = -1;
    end

end

function F = flux_fstar_minus_f1star(cfg,grid,state,proj_info)

    hx = grid.h_mesh(grid.x_modes(1));
    hy = grid.h_mesh(grid.x_modes(2));

    rho = ht.evaluate_slice(compute_rho(grid,state.f_ht),1:grid.N_mesh(grid.x_modes(1)),1:grid.N_mesh(grid.x_modes(2)));
    J   = compute_current_density(grid,state.f_ht);
    K   = compute_kinetic_energy_density(grid,state.f_ht);

    f1_star_ht = get_f1_ht(cfg,grid,rho,J,K,proj_info);

    F2_x_plus    = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{2,1},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{2,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F2_x_minus   = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{2,2},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{2,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F2_y_plus    = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{2,3},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{2,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F2_y_minus   = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{2,4},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{2,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F3_x_plus    = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{3,1},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{3,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F3_x_minus   = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{3,2},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{3,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2))); 

    F3_y_plus    = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{3,3},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{3,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F3_y_minus   = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{3,4},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{3,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F4_x_1_plus  = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{4,1},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{4,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_x_1_minus = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{4,2},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{4,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_x_2_plus  = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{4,3},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{4,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_x_2_minus = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{4,4},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{4,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F4_x_plus  = F4_x_1_plus  + F4_x_2_plus;
    F4_x_minus = F4_x_1_minus + F4_x_2_minus;

    F4_y_1_plus  = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{5,1},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{5,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_y_1_minus = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{5,2},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{5,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_y_2_plus  = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{5,3},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{5,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_y_2_minus = ht.evaluate_slice(v_contraction(state.f_ht,grid.KFVS.F_list{5,4},grid.v_modes),1:grid.N_mesh(1),1,1:grid.N_mesh(3),1) - reshape(ht.evaluate_fiber(v_contraction(f1_star_ht,grid.KFVS.F_list{5,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    
    F4_y_plus  = F4_y_1_plus  + F4_y_2_plus;
    F4_y_minus = F4_y_1_minus + F4_y_2_minus;

    F2_x_plus_interface  = FDWENO5p(F2_x_plus);
    F2_x_minus_interface = FDWENO5m(F2_x_minus);

    F2_y_plus_interface  = FDWENO5p(F2_y_plus');
    F2_y_minus_interface = FDWENO5m(F2_y_minus');

    F3_x_plus_interface  = FDWENO5p(F3_x_plus);
    F3_x_minus_interface = FDWENO5m(F3_x_minus);

    F3_y_plus_interface  = FDWENO5p(F3_y_plus');
    F3_y_minus_interface = FDWENO5m(F3_y_minus');

    F4_x_plus_interface  = FDWENO5p(F4_x_plus);
    F4_x_minus_interface = FDWENO5m(F4_x_minus);

    F4_y_plus_interface  = FDWENO5p(F4_y_plus');
    F4_y_minus_interface = FDWENO5m(F4_y_minus');
    
    F2_x_interface = F2_x_plus_interface + F2_x_minus_interface;
    F2_y_interface = F2_y_plus_interface + F2_y_minus_interface;

    F3_x_interface = F3_x_plus_interface + F3_x_minus_interface;
    F3_y_interface = F3_y_plus_interface + F3_y_minus_interface;

    F4_x_interface = F4_x_plus_interface + F4_x_minus_interface;
    F4_y_interface = F4_y_plus_interface + F4_y_minus_interface;

    F2_x = F2_x_interface - circshift(F2_x_interface,1); F2_x = F2_x(:);
    F2_y = F2_y_interface - circshift(F2_y_interface,1); F2_y = F2_y'; F2_y = F2_y(:);

    F3_x = F3_x_interface - circshift(F3_x_interface,1); F3_x = F3_x(:);
    F3_y = F3_y_interface - circshift(F3_y_interface,1); F3_y = F3_y'; F3_y = F3_y(:);

    F4_x = F4_x_interface - circshift(F4_x_interface,1); F4_x = F4_x(:);
    F4_y = F4_y_interface - circshift(F4_y_interface,1); F4_y = F4_y'; F4_y = F4_y(:);
    
    F  = [zeros(prod(grid.N_mesh(grid.x_modes)),1); F2_x/hx + F2_y/hy; F3_x/hx + F3_y/hy; F4_x/hx + F4_y/hy];

end

function F = v_contraction(f_ht,F_list,v_modes)

    F = ht.mode_apply_function(f_ht,F_list,v_modes);

end

function F = flux_f1M(cfg,grid,U,E,proj_info)

    hx = grid.h_mesh(grid.x_modes(1));
    hy = grid.h_mesh(grid.x_modes(2));

    rho  = U(1:grid.NxNy);
    J{1} = U(grid.NxNy+1:2*grid.NxNy);
    J{2} = U(2*grid.NxNy+1:3*grid.NxNy);
    K    = U(3*grid.NxNy+1:4*grid.NxNy) - 0.5*(E{1}(:)).^2 - 0.5*(E{2}(:)).^2;

    f1M = get_f1_ht(cfg,grid,rho,J,K,proj_info);
    
    F1_x_plus    = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{1,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F1_x_minus   = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{1,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F1_y_plus    = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{1,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F1_y_minus   = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{1,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F2_x_plus    = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{2,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F2_x_minus   = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{2,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F2_y_plus    = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{2,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F2_y_minus   = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{2,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F3_x_plus    = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{3,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F3_x_minus   = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{3,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2))); 

    F3_y_plus    = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{3,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F3_y_minus   = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{3,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F4_x_1_plus  = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{4,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_x_1_minus = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{4,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_x_2_plus  = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{4,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_x_2_minus = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{4,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));

    F4_x_plus  = F4_x_1_plus  + F4_x_2_plus;
    F4_x_minus = F4_x_1_minus + F4_x_2_minus;

    F4_y_1_plus  = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{5,1},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_y_1_minus = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{5,2},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_y_2_plus  = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{5,3},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    F4_y_2_minus = reshape(ht.evaluate_fiber(v_contraction(f1M,grid.KFVS.F_list{5,4},[2 3]),1:grid.NxNy,1,1),grid.N_mesh(grid.x_modes(1)),grid.N_mesh(grid.x_modes(2)));
    
    F4_y_plus  = F4_y_1_plus  + F4_y_2_plus;
    F4_y_minus = F4_y_1_minus + F4_y_2_minus;
    
    F1_x_plus_interface  = FDWENO5p(F1_x_plus);
    F1_x_minus_interface = FDWENO5m(F1_x_minus);

    F1_y_plus_interface  = FDWENO5p(F1_y_plus');
    F1_y_minus_interface = FDWENO5m(F1_y_minus');

    F2_x_plus_interface  = FDWENO5p(F2_x_plus);
    F2_x_minus_interface = FDWENO5m(F2_x_minus);

    F2_y_plus_interface  = FDWENO5p(F2_y_plus');
    F2_y_minus_interface = FDWENO5m(F2_y_minus');

    F3_x_plus_interface  = FDWENO5p(F3_x_plus);
    F3_x_minus_interface = FDWENO5m(F3_x_minus);

    F3_y_plus_interface  = FDWENO5p(F3_y_plus');
    F3_y_minus_interface = FDWENO5m(F3_y_minus');

    F4_x_plus_interface  = FDWENO5p(F4_x_plus);
    F4_x_minus_interface = FDWENO5m(F4_x_minus);

    F4_y_plus_interface  = FDWENO5p(F4_y_plus');
    F4_y_minus_interface = FDWENO5m(F4_y_minus');
    
    F1_x_interface = F1_x_plus_interface + F1_x_minus_interface;
    F1_y_interface = F1_y_plus_interface + F1_y_minus_interface;

    F2_x_interface = F2_x_plus_interface + F2_x_minus_interface;
    F2_y_interface = F2_y_plus_interface + F2_y_minus_interface;

    F3_x_interface = F3_x_plus_interface + F3_x_minus_interface;
    F3_y_interface = F3_y_plus_interface + F3_y_minus_interface;

    F4_x_interface = F4_x_plus_interface + F4_x_minus_interface;
    F4_y_interface = F4_y_plus_interface + F4_y_minus_interface;

    F1_x = F1_x_interface - circshift(F1_x_interface,1); F1_x = F1_x(:);
    F1_y = F1_y_interface - circshift(F1_y_interface,1); F1_y = F1_y'; F1_y = F1_y(:);

    F2_x = F2_x_interface - circshift(F2_x_interface,1); F2_x = F2_x(:);
    F2_y = F2_y_interface - circshift(F2_y_interface,1); F2_y = F2_y'; F2_y = F2_y(:);

    F3_x = F3_x_interface - circshift(F3_x_interface,1); F3_x = F3_x(:);
    F3_y = F3_y_interface - circshift(F3_y_interface,1); F3_y = F3_y'; F3_y = F3_y(:);

    F4_x = F4_x_interface - circshift(F4_x_interface,1); F4_x = F4_x(:);
    F4_y = F4_y_interface - circshift(F4_y_interface,1); F4_y = F4_y'; F4_y = F4_y(:);
    
    F  = [F1_x/hx + F1_y/hy; F2_x/hx + F2_y/hy; F3_x/hx + F3_y/hy; F4_x/hx + F4_y/hy];

end