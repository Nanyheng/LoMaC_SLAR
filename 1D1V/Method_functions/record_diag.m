function diag = record_diag(diag, grid, state)
    if diag.k == diag.cap
        newcap = 2*diag.cap;
        diag.t(newcap,1)         = 0;   % double the capacity
        diag.mass(newcap,1)      = 0;
        diag.momentum(newcap,1)  = 0;
        diag.energy(newcap,1)    = 0;
        diag.E_energy(newcap,1)  = 0;
        diag.rank_SVD(newcap,1)  = 0;
        diag.rank_ACA(newcap,1)  = 0;
        diag.newton(newcap,1)    = 0;
        diag.krylov(newcap,1)    = 0;
        diag.JFNK_conv(newcap,1) = 0;
        diag.cap = newcap;
    end
    diag.k = diag.k + 1;
    k = diag.k;
    Nx= grid.N_mesh(1);
    diag.t(k)    = state.t;
    diag.mass(k) = sum(state.f.U*(state.f.S.*state.f.V'*ones(grid.N_mesh(1),1)))*grid.h_mesh(1)*grid.h_mesh(2);
    diag.momentum(k) = sum(state.f.U*(state.f.S.*state.f.V'*grid.v))*grid.h_mesh(1)*grid.h_mesh(2);
    diag.E_energy(k) = sum(0.5*state.E.^2)*grid.h_mesh(1);
    diag.energy(k)   = sum(0.5*state.f.U*(state.f.S.*state.f.V'*grid.v.^2))*grid.h_mesh(1)*grid.h_mesh(2) + diag.E_energy(k);
    diag.rank_SVD(k) = state.f.r_SVD;
    diag.rank_ACA(k) = state.f.r_ACA;
    diag.newton(k)   = length(state.JFNK.iter);
    diag.krylov(k)   = mean(state.JFNK.iter);
    diag.JFNK_conv(k)= state.JFNK.converged_id;
end