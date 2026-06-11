function diag = record_diag(test_, diag, grid, state, diag_tp)

if test_.type_num == 1
    if diag.k == diag.cap
        newcap = 2*diag.cap;
        diag.t(newcap,1)          = 0;   % double the capacity
        diag.mass(newcap,1)       = 0;
        diag.momentum(newcap,1:2) = [0, 0];
        diag.energy(newcap,1)     = 0;
        diag.E_energy(newcap,1)   = 0;
        diag.rank_ht(newcap,1:7)  = zeros(1,7);
        diag.rank_htaca(newcap,1:7) = zeros(1,7);
        diag.newton(newcap,1)     = 0;
        diag.krylov(newcap,1)     = 0;
        diag.JFNK_conv(newcap,1)  = 0;
        diag.wall_time(newcap,1)  = 0;
        diag.cap = newcap;
    end
    diag.k = diag.k + 1;
    k = diag.k;
    diag.t(k)            = state.t;
    diag.E_energy(k)     = compute_electric_field_energy_full(grid,state.E_field);
    diag.mass(k)         = compute_tmass(grid,state.f_ht) + compute_tmass_tree3d(grid,state.f_cor);
    diag.momentum(k,:)   = compute_momentum(grid,state.f_ht) + compute_momentum_tree3d(grid,state.f_cor);
    diag.energy(k)       = diag.E_energy(k) + compute_kinetic_energy(grid,state.f_ht) + compute_kinetic_energy_tree3d(grid,state.f_cor);
    diag.rank_ht(k,:)    = state.f_ht.rank;
    r12 = length(state.pivot_index{2}{1});
    r34 = length(state.pivot_index{3}{1});
    r1  = 0;
    r2  = 0;
    r3  = 0;
    r4  = 0;
    for i = 1: 1: r12
        r1 = r1 + length(state.pivot_index{4}{i});
        r2 = r2 + length(state.pivot_index{5}{i});
    end
    for i = 1: 1: r34
        r3 = r3 + length(state.pivot_index{6}{i});
        r4 = r4 + length(state.pivot_index{7}{i});
    end
    diag.rank_htaca(k,:) = [1, r12, r34, r1, r2, r3, r4];
    diag.compress(k)     = compute_comp_ratio_ht_4d(diag.rank_ht(k,:),grid.N_mesh);
    diag.newton(k)       = length(state.JFNK.iter);
    diag.krylov(k)       = mean(state.JFNK.iter);
    diag.JFNK_conv(k)    = state.JFNK.converged_id;
    diag.wall_time(k)    = state.wall_time;

end

end

function compression_ratio = compute_comp_ratio_ht_4d(rank_ht,modesizes)

    compression_ratio = rank_ht(2)*rank_ht(4)*rank_ht(5) + ...
                        rank_ht(3)*rank_ht(6)*rank_ht(7) + ...
                        modesizes(1)*rank_ht(4) + ...
                        modesizes(2)*rank_ht(5) + ...
                        modesizes(3)*rank_ht(6) + ...
                        modesizes(4)*rank_ht(7);
    compression_ratio = compression_ratio/prod(modesizes);

end