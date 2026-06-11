function hist = lomac_BDF(cfg, grid, hist)

hist_idx = state_hist_idx(hist,0:hist.size-1);
n        = hist_idx(1);
[a, b] = BDF_coeff(hist,hist_idx);

Nx = grid.N_mesh(1);
dt = hist.buf(n).t - hist.buf(hist_idx(2)).t;

proj_info = lomac_orthog_basis(grid,hist.buf(n).f.U,hist.buf(n).f.S,hist.buf(n).f.V);

F2 = flux_fstar_minus_f1star(grid,hist.buf(n),proj_info);

G                   = @(U) remainder_G_stage_BDF(U);
[U_new,status,opts] = JacobianFreeNewtonKrylov(G,hist.buf(n).U,cfg.JFNK.opt); % JFNK interation
E_new = get_E_field_FFT(grid,U_new(1:Nx));

[U1_star, U2_star] = get_f1_compo(grid,hist.buf(n).U(1:Nx),hist.buf(n).U(Nx+1:2*Nx),hist.buf(n).U(2*Nx+1:end) - 0.5*hist.buf(n).E.^2,proj_info);
[U1, U2] = get_f1_compo(grid,U_new(1:Nx),U_new(Nx+1:2*Nx),U_new(2*Nx+1:end) - 0.5*E_new.^2,proj_info);

hist.buf(n).f.U = [hist.buf(n).f.U, -U1_star+U1];
hist.buf(n).f.V = [hist.buf(n).f.V, U2];
hist.buf(n).f.S = [hist.buf(n).f.S;1;1;1];

hist.buf(n).U = U_new;
hist.buf(n).E = E_new;

hist.buf(n).corrected = true;

hist.buf(n).JFNK.iter = status.krylov_stats.linear_steps;
hist.buf(n).JFNK.converged_id = status.converged_id;

    function G = remainder_G_stage_BDF(U)
        
        % Flux term
        E  = get_E_field_FFT(grid,U(1:Nx));
        F1 = flux_f1M(grid,U,E,proj_info);
        F  = F1 + F2;
    
        cJ = sum(U(Nx+1:2*Nx))*grid.h_mesh(1)/grid.dom_len(1);
        % Source term
        S = zeros(3*Nx,1);
        S(Nx+1:2*Nx) = U(1:Nx).*E;
        S(2*Nx+1:3*Nx) = cJ*E;

        G = U;
        for l = 1: hist.size-1
            G = G + a(l)*hist.buf(hist_idx(l+1)).U;
        end

        G = G + b*( -(dt/grid.h_mesh(1))*F + dt*S );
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

function proj_info = lomac_orthog_basis(grid,U,S,V)

    % proj_info.weight = grid.h_mesh(1)*ones(1,grid.N_mesh(1))*U*(S.*V')/grid.dom_len(1);
    proj_info.weight = abs(V(:,1));
    
    % proj_info.weight = abs(proj_info.weight(:));

    proj_info.q_0 = ones(grid.N_mesh(1),1);

    proj_info.c_v = sum(grid.v.*proj_info.weight)/sum(proj_info.weight);
    proj_info.q_1 = grid.v - proj_info.c_v;

    proj_info.c_v2 = [sum(grid.v.^2.*proj_info.weight)/sum(proj_info.weight) sum(grid.v.^2.*proj_info.q_1.*proj_info.weight)/sum(proj_info.q_1.^2.*proj_info.weight)];
    proj_info.q_2  = grid.v.^2 - proj_info.c_v2(1) - proj_info.c_v2(2)*proj_info.q_1;

    proj_info.q_0_norm_square = sum(proj_info.q_0.^2.*proj_info.weight);
    proj_info.q_1_norm_square = sum(proj_info.q_1.^2.*proj_info.weight);
    proj_info.q_2_norm_square = sum(proj_info.q_2.^2.*proj_info.weight);

end

function F = flux_fstar_minus_f1star(grid,state,proj_info)

    % f1 = U1 * U2'
    rho = state.U(1:grid.N_mesh(1));
    J   = state.U(grid.N_mesh(1)+1:2*grid.N_mesh(1));
    K   = state.U(2*grid.N_mesh(1)+1:end) - 0.5*state.E.^2;

    % f1 = U1 * U2'
    [U1, U2] = get_f1_compo(grid,rho,J,K,proj_info);

    % F1_plus  = ( state.f.U*(state.f.S.*state.f.V'*grid.vp(:,1)) - U1*(U2'*grid.vp(:,1)) ) * grid.h_mesh(2);
    % F1_minus = ( state.f.U*(state.f.S.*state.f.V'*grid.vm(:,1)) - U1*(U2'*grid.vm(:,1)) ) * grid.h_mesh(2);
    % F2_plus  = ( state.f.U*(state.f.S.*state.f.V'*grid.vp(:,2)) - U1*(U2'*grid.vp(:,2)) ) * grid.h_mesh(2);
    % F2_minus = ( state.f.U*(state.f.S.*state.f.V'*grid.vm(:,2)) - U1*(U2'*grid.vm(:,2)) ) * grid.h_mesh(2);
    F3_plus  = ( state.f.U*(state.f.S.*state.f.V'*grid.vp(:,3)) - U1*(U2'*grid.vp(:,3)) ) * grid.h_mesh(2);
    F3_minus = ( state.f.U*(state.f.S.*state.f.V'*grid.vm(:,3)) - U1*(U2'*grid.vm(:,3)) ) * grid.h_mesh(2);
    
    % F1_plus_interface  = FDWENO5p(F1_plus);
    % F1_minus_interface = FDWENO5m(F1_minus);
    % 
    % F2_plus_interface  = FDWENO5p(F2_plus);
    % F2_minus_interface = FDWENO5m(F2_minus);
    
    F3_plus_interface  = FDWENO5p(F3_plus);
    F3_minus_interface = FDWENO5m(F3_minus);
    
    % F1_interface = F1_plus_interface + F1_minus_interface;
    % F2_interface = F2_plus_interface + F2_minus_interface;
    F3_interface = F3_plus_interface + F3_minus_interface;
    
    F  = [zeros(grid.N_mesh(1),1); zeros(grid.N_mesh(1),1); F3_interface - circshift(F3_interface,1)];

end

function F = flux_f1M(grid,U,E,proj_info)

    rho = U(1:grid.N_mesh(1));
    J   = U(grid.N_mesh(1)+1:2*grid.N_mesh(1));
    K   = U(2*grid.N_mesh(1)+1:end) - 0.5*E.^2;

    % f1 = U1 * U2'
    [U1, U2] = get_f1_compo(grid,rho,J,K,proj_info);
    
    F1_plus  = U1*(U2'*grid.vp(:,1))*grid.h_mesh(2);
    F1_minus = U1*(U2'*grid.vm(:,1))*grid.h_mesh(2);
    F2_plus  = U1*(U2'*grid.vp(:,2))*grid.h_mesh(2);
    F2_minus = U1*(U2'*grid.vm(:,2))*grid.h_mesh(2);
    F3_plus  = U1*(U2'*grid.vp(:,3))*grid.h_mesh(2);
    F3_minus = U1*(U2'*grid.vm(:,3))*grid.h_mesh(2);
    
    F1_plus_interface  = FDWENO5p(F1_plus);
    F1_minus_interface = FDWENO5m(F1_minus);
    
    F2_plus_interface  = FDWENO5p(F2_plus);
    F2_minus_interface = FDWENO5m(F2_minus);
    
    F3_plus_interface  = FDWENO5p(F3_plus);
    F3_minus_interface = FDWENO5m(F3_minus);
    
    F1_interface = F1_plus_interface + F1_minus_interface;
    F2_interface = F2_plus_interface + F2_minus_interface;
    F3_interface = F3_plus_interface + F3_minus_interface;
    
    F  = [F1_interface - circshift(F1_interface,1); F2_interface - circshift(F2_interface,1); F3_interface - circshift(F3_interface,1)];

end

function [U1, U2] = get_f1_compo(grid,rho,J,K,proj_info)

    U1 = [rho/proj_info.q_0_norm_square, (J-proj_info.c_v*rho)/proj_info.q_1_norm_square, (2*K-(proj_info.c_v2(1)-proj_info.c_v2(2)*proj_info.c_v)*rho-proj_info.c_v2(2)*J)/proj_info.q_2_norm_square];
    U2 = [proj_info.q_0.*proj_info.weight, (proj_info.q_1.*proj_info.weight), (proj_info.q_2.*proj_info.weight)];

    U1 = U1/grid.h_mesh(2);

end



