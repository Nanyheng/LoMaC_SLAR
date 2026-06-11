function f1_ht = get_f1_ht(cfg,grid,rho,J,K,proj_info)

    rho  = rho(:);
    J{1} = J{1}(:);
    J{2} = J{2}(:);
    K    = K(:);

    f1_ht = ht.zeros(cfg.ht.tree_3d);
    
    f1_ht.U{f1_ht.tree.dim2ind(1)} = [rho/proj_info.Q0_norm_square   (J{1} - proj_info.r_12(1)*rho)/proj_info.Q1_norm_square(1) ...
                                      (J{2} - proj_info.r_12(2)*rho)/proj_info.Q1_norm_square(2) ...
                                      (2*K - (proj_info.r_13(1)+proj_info.r_13(2))*rho - proj_info.r_23(1)*(J{1} - proj_info.r_12(1)*rho) - proj_info.r_23(2)*(J{2} - proj_info.r_12(2)*rho) )/proj_info.Q2_norm_square];

    f1_ht.U{f1_ht.tree.dim2ind(2)} = [proj_info.q_0{1} proj_info.q_1{1} proj_info.q_2{1}].*proj_info.weight{1};
    f1_ht.U{f1_ht.tree.dim2ind(3)} = [proj_info.q_0{2} proj_info.q_1{2} proj_info.q_2{2}].*proj_info.weight{2};

    f1_ht.B{1} = eye(4) / prod(grid.h_mesh(grid.v_modes));

    f1_ht.B{3} = zeros(3,3,4);

    f1_ht.B{3}(1,1,1) = 1;
    f1_ht.B{3}(2,1,2) = 1;
    f1_ht.B{3}(1,2,3) = 1;
    f1_ht.B{3}(3,1,4) = 1;
    f1_ht.B{3}(1,3,4) = 1;

    f1_ht.rank = [1 4 4 3 3];

end