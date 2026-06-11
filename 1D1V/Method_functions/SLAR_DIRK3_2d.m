function state_new = SLAR_DIRK3_2d(cfg,grid,state,t_new)

    dt = t_new - state.t;

    Nx = grid.N_mesh(1);
    hx = grid.h_mesh(1);

    % Stage 1
    state_1 = SLAR_2d(cfg,grid,state,state.t + dt*cfg.time.DIRK3.c(1));
    proj_info = lomac_orthog_basis(grid,state_1.f.U,state_1.f.S,state_1.f.V);
    F2 = flux_fstar_minus_f1star(grid,state_1,proj_info);
    G                   = @(U) remainder_G_stage1_DIRK3(U,state.U,F2,cfg.time.DIRK3.A(1,1));
    [U_new,status,opts] = JacobianFreeNewtonKrylov(G,state_1.U,cfg.JFNK.opt); % JFNK interation
    E_new = get_E_field_FFT(grid,U_new(1:Nx));

    [U1_star, U2_star] = get_f1_compo(grid,state_1.U(1:Nx),state_1.U(Nx+1:2*Nx),state_1.U(2*Nx+1:end) - 0.5*state_1.E.^2,proj_info);
    [U1, U2] = get_f1_compo(grid,U_new(1:Nx),U_new(Nx+1:2*Nx),U_new(2*Nx+1:end) - 0.5*E_new.^2,proj_info);
    
    state_1.f.U = [state_1.f.U, -U1_star+U1];
    state_1.f.V = [state_1.f.V, U2];
    state_1.f.S = [state_1.f.S;1;1;1];
    
    state_1.U = U_new;
    state_1.E = E_new;
    
    state_1.corrected = true;
    
    state_1.JFNK.iter = status.krylov_stats.linear_steps;
    state_1.JFNK.converged_id = status.converged_id;

    [G1, dU1] = remainder_G_stage1_DIRK3(U_new,state.U,F2,cfg.time.DIRK3.A(1,1));

    % Stage 2
    state_2   = SLAR_2d(cfg,grid,state,state.t + dt*cfg.time.DIRK3.c(2));
    proj_info = lomac_orthog_basis(grid,state_2.f.U,state_2.f.S,state_2.f.V);
    F2        = flux_fstar_minus_f1star(grid,state_2,proj_info);
    G                   = @(U) remainder_G_stage2_DIRK3(U,state.U,dU1,F2,cfg.time.DIRK3.A(2,1),cfg.time.DIRK3.A(2,2));
    [U_new,status,opts] = JacobianFreeNewtonKrylov(G,state_1.U,cfg.JFNK.opt); % JFNK interation
    E_new = get_E_field_FFT(grid,U_new(1:Nx));
    [U1_star, U2_star] = get_f1_compo(grid,state_2.U(1:Nx),state_2.U(Nx+1:2*Nx),state_2.U(2*Nx+1:end) - 0.5*state_2.E.^2,proj_info);
    [U1, U2] = get_f1_compo(grid,U_new(1:Nx),U_new(Nx+1:2*Nx),U_new(2*Nx+1:end) - 0.5*E_new.^2,proj_info);
    
    state_2.f.U = [state_2.f.U, -U1_star+U1];
    state_2.f.V = [state_2.f.V, U2];
    state_2.f.S = [state_2.f.S;1;1;1];
    
    state_2.U = U_new;
    state_2.E = E_new;
    
    state_2.corrected = true;
    
    state_2.JFNK.iter = status.krylov_stats.linear_steps;
    state_2.JFNK.converged_id = status.converged_id;

    [G2, dU2] = remainder_G_stage2_DIRK3(U_new,state.U,dU1,F2,cfg.time.DIRK3.A(2,1),cfg.time.DIRK3.A(2,2));

    % Stage 3
    state_new = SLAR_2d(cfg,grid,state,t_new);
    proj_info = lomac_orthog_basis(grid,state_new.f.U,state_new.f.S,state_new.f.V);
    F2 = flux_fstar_minus_f1star(grid,state_new,proj_info);
    G                   = @(U) remainder_G_stage3_DIRK3(U,state.U,dU1,dU2,F2,cfg.time.DIRK3.A(3,1),cfg.time.DIRK3.A(3,2),cfg.time.DIRK3.A(3,3));
    [U_new,status,opts] = JacobianFreeNewtonKrylov(G,state_1.U,cfg.JFNK.opt); % JFNK interation
    E_new = get_E_field_FFT(grid,U_new(1:Nx));
    [U1_star, U2_star] = get_f1_compo(grid,state_new.U(1:Nx),state_new.U(Nx+1:2*Nx),state_new.U(2*Nx+1:end) - 0.5*state_new.E.^2,proj_info);
    [U1, U2] = get_f1_compo(grid,U_new(1:Nx),U_new(Nx+1:2*Nx),U_new(2*Nx+1:end) - 0.5*E_new.^2,proj_info);
    
    state_new.f.U = [state_new.f.U, -U1_star+U1];
    state_new.f.V = [state_new.f.V, U2];
    state_new.f.S = [state_new.f.S;1;1;1];
    
    state_new.U = U_new;
    state_new.E = E_new;
    
    state_new.corrected = true;
    
    state_new.JFNK.iter = status.krylov_stats.linear_steps;
    state_new.JFNK.converged_id = status.converged_id;


    state_new.t = t_new;

    function [G, dU] = remainder_G_stage1_DIRK3(U,Un,F2,a11)
        
        % Flux term
        E         = get_E_field_FFT(grid, U(1:Nx));
        F1        = flux_f1M(grid,U,E,proj_info);
        F         = F1 + F2;

        cJ = sum(U(Nx+1:2*Nx))*grid.h_mesh(1)/grid.dom_len(1);
        % Source term
        S = zeros(3*Nx,1);
        S(Nx+1:2*Nx) = U(1:Nx).*E;
        S(2*Nx+1:3*Nx) = cJ*E;

        dU = (-F/hx + S);

        G = U - Un - a11*dt*dU;
    end

    function [G, dU] = remainder_G_stage2_DIRK3(U,Un,dU1,F2,a21,a22)
        
        % Flux term
        E         = get_E_field_FFT(grid, U(1:Nx));
        F1        = flux_f1M(grid,U,E,proj_info);
        F         = F1 + F2;

        cJ = sum(U(Nx+1:2*Nx))*grid.h_mesh(1)/grid.dom_len(1);
        % Source term
        S = zeros(3*Nx,1);
        S(Nx+1:2*Nx) = U(1:Nx).*E;
        S(2*Nx+1:3*Nx) = cJ*E;

        dU = (-F/hx + S);

        G = U - Un - a21*dt*dU1 - a22*dt*dU;
    end

    function [G, dU] = remainder_G_stage3_DIRK3(U,Un,dU1,dU2,F2,a31,a32,a33)
        
        % Flux term
        E         = get_E_field_FFT(grid, U(1:Nx));
        F1        = flux_f1M(grid,U,E,proj_info);
        F         = F1 + F2;

        cJ = sum(U(Nx+1:2*Nx))*grid.h_mesh(1)/grid.dom_len(1);
        % Source term
        S = zeros(3*Nx,1);
        S(Nx+1:2*Nx) = U(1:Nx).*E;
        S(2*Nx+1:3*Nx) = cJ*E;

        dU = (-F/hx + S);

        G = U - Un - a31*dt*dU1 - a32*dt*dU2 - a33*dt*dU;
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
