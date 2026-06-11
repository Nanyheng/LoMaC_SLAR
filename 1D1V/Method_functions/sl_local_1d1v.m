function f_new = sl_local_1d1v(i, j, f_preT, E, grid, dt, coeff)

    % -------------------------------------------------------------
    % Step 0: ensure index vectors are column vectors (Nx1)
    % -------------------------------------------------------------
    vars = {i, j};
    vars = cellfun(@(x) x(:), vars, 'UniformOutput', false);
    [i, j] = deal(vars{:});

    % Length of evaluation batch
    N = max(cellfun(@length, vars));

    % Build index matrix [ix, iv]
    index = [i.*ones(N,1), j.*ones(N,1)];

    % -------------------------------------------------------------
    % Step 1: physical coordinates from indices
    % -------------------------------------------------------------
    coor = zeros(N,2);
    coor(:,1) = grid.x_extend(grid.n_ghost+index(:,1),1);  % x position
    coor(:,2) = grid.v_extend(grid.n_ghost+index(:,2),1);  % v position

    % -------------------------------------------------------------
    % Step 2: RK-3 characteristic tracing
    % -------------------------------------------------------------
    % Stage 1
    coor_1 = zeros(N,2);
    coor_1(:,1) = coor(:,1) - coeff * coor(:,2) * dt;
    coor_1(:,2) = coor(:,2) - E(index(:,1)) * dt;

    % Stage 2
    % Interpolate E at shifted coordinates (coor_1(:,1))
    E_coor_1 = evaluate_E_by_Rec(E, coor_1(:,1), grid);
    coor_2   = zeros(N,2);
    coor_2(:,1) = 0.75 * coor(:,1) + 0.25 * (coor_1(:,1) - coeff * coor_1(:,2) * dt);
    coor_2(:,2) = 0.75 * coor(:,2) + 0.25 * (coor_1(:,2) - E_coor_1(:) * dt);

    % Stage 3
    E_coor_2 = evaluate_E_by_Rec(E, coor_2(:,1), grid);
    coor_s   = zeros(N,2);
    coor_s(:,1) = (1/3) * coor(:,1) + (2/3) * (coor_2(:,1) - coeff * coor_2(:,2) * dt);
    coor_s(:,2) = (1/3) * coor(:,2) + (2/3) * (coor_2(:,2) - E_coor_2(:) * dt);

    % -------------------------------------------------------------
    % Step 3: map departure points back to grid indices
    % -------------------------------------------------------------
    id_ = ceil((coor_s - grid.dom_min) ./ grid.h_mesh);  % [ix, iv] integer indices

    % Compute normalized local coordinates xi
    xi  = (coor_s(:,1) - grid.x_extend(id_(:,1)+grid.n_ghost,1)) / grid.h_mesh(1);
    eta = (coor_s(:,2) - grid.v_extend(id_(:,2)+grid.n_ghost,1)) / grid.h_mesh(2);

    wx_m = 0.5 * xi .* (xi - 1);    % w_{-1}(xi)
    wx_0 = 1 - xi.^2;               % w_0(xi)
    wx_p = 0.5 * xi .* (xi + 1);    % w_{+1}(xi)
    
    wy_m = 0.5 * eta .* (eta - 1);
    wy_0 = 1 - eta.^2;
    wy_p = 0.5 * eta .* (eta + 1);

    % -------------------------------------------------------------
    % Step 4: collect stencil indices for reconstruction
    % -------------------------------------------------------------
    idx_s = [grid.x_extend(id_(:,1)-1+grid.n_ghost,2), ...
             grid.x_extend(id_(:,1)+  grid.n_ghost,2), ...
             grid.x_extend(id_(:,1)+1+grid.n_ghost,2)];

    idv_s = [grid.v_extend(id_(:,2)-1+grid.n_ghost,2), ...
             grid.v_extend(id_(:,2)+  grid.n_ghost,2), ...
             grid.v_extend(id_(:,2)+1+grid.n_ghost,2)];

    % -------------------------------------------------------------
    % Step 5: reconstruct distribution function f at departure points
    % -------------------------------------------------------------
    U = wx_m.*f_preT.U(idx_s(:,1),:) + wx_0.*f_preT.U(idx_s(:,2),:) + wx_p.*f_preT.U(idx_s(:,3),:);
    V = wy_m.*f_preT.V(idv_s(:,1),:) + wy_0.*f_preT.V(idv_s(:,2),:) + wy_p.*f_preT.V(idv_s(:,3),:);

    f_new = sum((U .* f_preT.S') .* V, 2);

end
