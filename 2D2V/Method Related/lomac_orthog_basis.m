function proj_info = lomac_orthog_basis(cfg,grid,f_ht)

    proj_info.weight   = cell(1,grid.d_v);
    proj_info.q_0      = cell(1,grid.d_v);
    proj_info.q_1      = cell(1,grid.d_v);
    proj_info.q_2      = cell(1,grid.d_v);
    proj_info.q_0_norm_square = zeros(1,grid.d_v);
    proj_info.q_1_norm_square = zeros(1,grid.d_v);
    proj_info.q_2_norm_square = zeros(1,grid.d_v);
    proj_info.Q1_norm_square  = zeros(1,grid.d_v);
    for d = 1: grid.d_v
        % Orient the leading velocity vector, then impose a positive floor.
        u = f_ht.U{cfg.ht.tree_4d.dim2ind(grid.v_modes(d))}(:,1);
        [peak,pivot] = max(abs(u));
        assert(all(isfinite(u)) && peak > 0, ...
            'LoMaC:Weight','Invalid leading velocity vector.');
        u = sign(u(pivot))*u;
        proj_info.weight{d} = max(u,1e-12*peak);
        
        proj_info.q_0{d}  = ones(grid.N_mesh(grid.v_modes(d)),1);
        proj_info.q_0_norm_square(d) = sum(proj_info.weight{d});
    
        proj_info.r_12(d) = dot(grid.v{d},proj_info.weight{d}) / sum(proj_info.weight{d});
        proj_info.q_1{d}  = (grid.v{d} - proj_info.r_12(d));
        proj_info.q_1_norm_square(d) = dot(proj_info.q_1{d}.*proj_info.weight{d},proj_info.q_1{d});
    
        proj_info.r_13(d) = dot(grid.v{d}.^2,proj_info.weight{d}) / sum(proj_info.weight{d});
        proj_info.r_23(d) = dot(proj_info.q_1{d}.*proj_info.weight{d},grid.v{d}.^2) / dot(proj_info.q_1{d}.*proj_info.weight{d},proj_info.q_1{d});
        proj_info.q_2{d}  = grid.v{d}.^2 - proj_info.r_13(d) - proj_info.r_23(d)*proj_info.q_1{d};
        proj_info.q_2_norm_square(d) = dot(proj_info.q_2{d}.*proj_info.weight{d},proj_info.q_2{d});
    end

    proj_info.Q0_norm_square = prod(proj_info.q_0_norm_square);
    if grid.d_v == 2
        proj_info.Q1_norm_square(1) = proj_info.q_1_norm_square(1)*proj_info.q_0_norm_square(2);
        proj_info.Q1_norm_square(2) = proj_info.q_0_norm_square(1)*proj_info.q_1_norm_square(2);
        proj_info.Q2_norm_square    = proj_info.q_2_norm_square(1)*proj_info.q_0_norm_square(2) + proj_info.q_0_norm_square(1)*proj_info.q_2_norm_square(2);
    else
        proj_info.Q1_norm_square(1) = proj_info.q_1_norm_square(1)*proj_info.q_0_norm_square(2)*proj_info.q_0_norm_square(3);
        proj_info.Q1_norm_square(2) = proj_info.q_0_norm_square(1)*proj_info.q_1_norm_square(2)*proj_info.q_0_norm_square(3);
        proj_info.Q1_norm_square(3) = proj_info.q_0_norm_square(1)*proj_info.q_0_norm_square(2)*proj_info.q_1_norm_square(3);
        proj_info.Q2_norm_square    = proj_info.q_2_norm_square(1)*proj_info.q_0_norm_square(2)*proj_info.q_0_norm_square(3) + proj_info.q_0_norm_square(1)*proj_info.q_2_norm_square(2)*proj_info.q_0_norm_square(3) + ...
                                      proj_info.q_0_norm_square(1)*proj_info.q_0_norm_square(2)*proj_info.q_2_norm_square(3);
    end

end
