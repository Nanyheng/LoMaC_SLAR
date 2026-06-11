function f_new = sl_local_2d2v(i,j,p,q,f_preT,f_cor,E_field,grid,dt,coeff)
%SL_LOCAL_2D2V Run a local non-splitting semi-Lagrangian (SL) solver for the
%linear advection equation derived from the Vlasov-Poisson system.

    % Ensure all index vectors are column vectors
    vars = {i, j, p, q};
    vars = cellfun(@(x) x(:), vars, 'UniformOutput', false);
    [i, j, p, q] = deal(vars{:});
    
    % Compute the maximum length among all index vectors
    N = max(cellfun(@length, vars));

    % Create an N x 4 matrix to store the indexes
    index = [i.*ones(N,1) j.*ones(N,1) p.*ones(N,1) q.*ones(N,1)];

    % Determine the coordinates in the (x, vx, y, vy) domain from index
    coor = zeros(N,4);
    for d = 1: 2
        id = grid.x_modes(d);
        coor(:,id) = grid.x_extend{d}(grid.n_ghost+index(:,id),1);
    end
    for d = 1: 2
        id = grid.v_modes(d);
        coor(:,id) = grid.v_extend{d}(grid.n_ghost+index(:,id),1);
    end

    % Step 1: Characteristic tracing using a three-stage Runge-Kutta (RK-3) method
    % -------------------------------------------------------------------------------
    % Stage-1 of Runge-Kutta 3
    coor_1 = zeros(N,4);
    for d = 1: 2
        id = grid.x_modes(d);
        coor_1(:,id) = coor(:,id) - coeff * coor(:,grid.v_modes(d)) * dt;
    end
    for d = 1: 2
        % Coordinates in coor are aline with grid cell centers. We simply
        % apply ht.evaluate_index to get the electric field value at coor
        E_coor = E_field{d}(sub2ind(size(E_field{d}),index(:,grid.x_modes(1)),index(:,grid.x_modes(2))));
        id = grid.v_modes(d);
        coor_1(:,id) = coor(:,id) - E_coor * dt;
    end

    % Stage-2 of Runge-Kutta 3
    % Coordinates in coor_1 are no longer aline with grid cell centers. We
    % need to perform 2D reconstruction to recover the electric field
    % values at coor_1
    E_coor_1 = evaluate_E_by_Rec_full(E_field,coor_1(:,grid.x_modes), grid.x_extend, grid.dom_min(grid.x_modes), grid.h_mesh(grid.x_modes), grid.n_ghost, N);
    coor_2 = zeros(N,4);
    for d = 1: 2
        id = grid.x_modes(d);
        coor_2(:,id) = 0.75 * coor(:,id) + 0.25 * (coor_1(:,id) - coeff * coor_1(:,grid.v_modes(d)) * dt);
    end
    for d = 1: 2
        id = grid.v_modes(d);
        coor_2(:,id) = 0.75 * coor(:,id) + 0.25 * (coor_1(:,id) - E_coor_1(:,d) * dt);
    end

    % Stage-3 of Runge-Kutta 3
    E_coor_2 = evaluate_E_by_Rec_full(E_field,coor_2(:,grid.x_modes), grid.x_extend, grid.dom_min(grid.x_modes), grid.h_mesh(grid.x_modes), grid.n_ghost, N);
    coor_s = zeros(N,4);
    for d = 1: 2
        id = grid.x_modes(d);
        coor_s(:,id) = (1./3) * coor(:,id) + (2./3) * (coor_2(:,id) - coeff * coor_2(:,grid.v_modes(d)) * dt);
    end
    for d = 1: 2
        id = grid.v_modes(d);
        coor_s(:,id) = (1./3) * coor(:,id) + (2./3) * (coor_2(:,id) - E_coor_2(:,d) * dt);
    end

    % Step 2: Mapping physical coordinates of characteristic feet to grid indices
    % -----------------------------------------------------
    id_ = ceil((coor_s - grid.dom_min) ./ grid.h_mesh);  % Compute integer grid indices

    % Compute normalized local coordinates (xi) in each direction
    xi_s = cell(1,4);
    for d = 1: 2
        id = grid.x_modes(d);
        xi_s{id} = (coor_s(:,grid.x_modes(d)) - grid.x_extend{d}(id_(:,grid.x_modes(d))+grid.n_ghost,1)) / grid.h_mesh(grid.x_modes(d));
    end
    for d = 1: 2
        id = grid.v_modes(d);
        xi_s{id} = (coor_s(:,grid.v_modes(d)) - grid.v_extend{d}(id_(:,grid.v_modes(d))+grid.n_ghost,1)) / grid.h_mesh(grid.v_modes(d));
    end

    % Step 3: Determine stencil indices for reconstruction
    % ---------------------------------------------------
    % The second column of `grid.x_extend{1/2}` stores the corresponding grid indices
    id_s = cell(1,4);
    for d = 1: 2
        id = grid.x_modes(d);
        id_s{id} = [grid.x_extend{d}(id_(:,grid.x_modes(d))-1+grid.n_ghost,2), grid.x_extend{d}(id_(:,grid.x_modes(d))+grid.n_ghost,2), grid.x_extend{1}(id_(:,grid.x_modes(d))+1+grid.n_ghost,2)];
    end
    for d = 1: 2
        id = grid.v_modes(d);
        id_s{id} = [grid.v_extend{d}(id_(:,grid.v_modes(d))-1+grid.n_ghost,2), grid.v_extend{d}(id_(:,grid.v_modes(d))+grid.n_ghost,2), grid.v_extend{1}(id_(:,grid.v_modes(d))+1+grid.n_ghost,2)];
    end

    w_s = cell(1,4);
    for d = 1: 4
        w_s{d} =[0.5*xi_s{d}.*(xi_s{d}-1), 1 - xi_s{d}.^2, 0.5*xi_s{d}.*(xi_s{d} + 1)];
    end

    U1 = w_s{1}(:,1).*f_preT.U{4}(id_s{1}(:,1),:) + w_s{1}(:,2).*f_preT.U{4}(id_s{1}(:,2),:) + w_s{1}(:,3).*f_preT.U{4}(id_s{1}(:,3),:);
    U2 = w_s{2}(:,1).*f_preT.U{5}(id_s{2}(:,1),:) + w_s{2}(:,2).*f_preT.U{5}(id_s{2}(:,2),:) + w_s{2}(:,3).*f_preT.U{5}(id_s{2}(:,3),:);
    U3 = w_s{3}(:,1).*f_preT.U{6}(id_s{3}(:,1),:) + w_s{3}(:,2).*f_preT.U{6}(id_s{3}(:,2),:) + w_s{3}(:,3).*f_preT.U{6}(id_s{3}(:,3),:);
    U4 = w_s{4}(:,1).*f_preT.U{7}(id_s{4}(:,1),:) + w_s{4}(:,2).*f_preT.U{7}(id_s{4}(:,2),:) + w_s{4}(:,3).*f_preT.U{7}(id_s{4}(:,3),:);

    B12 = reshape(f_preT.B{2},f_preT.rank(4),[]);
    B34 = reshape(f_preT.B{3},f_preT.rank(6),[]);

    U12   = U1*B12;
    U2_rp = repmat(U2,1,f_preT.rank(2));
    U12   = get_Uparent(U12,U2_rp,[f_preT.rank(2) f_preT.rank(4) f_preT.rank(5)],N);

    U34   = U3*B34;
    U4_rp = repmat(U4,1,f_preT.rank(3));
    U34   = get_Uparent(U34,U4_rp,[f_preT.rank(3) f_preT.rank(6) f_preT.rank(7)],N);

    f_new = sum(U12*f_preT.B{1}.*U34,2);

    if ~isempty(f_cor)

        U12 =       w_s{1}(:,2).*w_s{2}(:,2).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,2),id_s{3}(:,2)),:);
        U12 = U12 + w_s{1}(:,1).*w_s{2}(:,2).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,1),id_s{3}(:,2)),:);
        U12 = U12 + w_s{1}(:,3).*w_s{2}(:,2).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,3),id_s{3}(:,2)),:);
        U12 = U12 + w_s{1}(:,2).*w_s{2}(:,1).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,2),id_s{3}(:,1)),:);
        U12 = U12 + w_s{1}(:,2).*w_s{2}(:,3).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,2),id_s{3}(:,3)),:);
        U12 = U12 + w_s{1}(:,1).*w_s{2}(:,1).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,1),id_s{3}(:,1)),:);
        U12 = U12 + w_s{1}(:,3).*w_s{2}(:,3).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,3),id_s{3}(:,3)),:);
        U12 = U12 + w_s{1}(:,1).*w_s{2}(:,3).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,1),id_s{3}(:,3)),:);
        U12 = U12 + w_s{1}(:,3).*w_s{2}(:,1).*f_cor.U{2}(sub2ind(grid.N_mesh(grid.x_modes),id_s{1}(:,3),id_s{3}(:,1)),:);

        U3 = w_s{2}(:,1).*f_cor.U{4}(id_s{2}(:,1),:) + w_s{2}(:,2).*f_cor.U{4}(id_s{2}(:,2),:) + w_s{2}(:,3).*f_cor.U{4}(id_s{2}(:,3),:);
        U4 = w_s{4}(:,1).*f_cor.U{5}(id_s{4}(:,1),:) + w_s{4}(:,2).*f_cor.U{5}(id_s{4}(:,2),:) + w_s{4}(:,3).*f_cor.U{5}(id_s{4}(:,3),:);

        B34 =  reshape(f_cor.B{3},f_cor.rank(4),[]);

        U34 = U3*B34;
        U4_rp = repmat(U4,1,f_cor.rank(3));
        U34   = get_Uparent(U34,U4_rp,[f_cor.rank(3) f_cor.rank(4) f_cor.rank(5)],N);

        f_new = f_new + sum(U12*f_cor.B{1}.*U34,2);

    end

end

function U12 = get_Uparent(U12,U2_rp,rk,N)
%GET_UPARENT Compute contracted parent node basis from preprocessed node information
%
%   U12 = get_Uparent(U12,U2_rp,rk,N)
%   
%   Inputs:
%       U12   - matrix representing the product of U1 and reshaped core tensor B 
%               (U12 = U1 * reshape(B, rk(1), []))
%       U2_rp - Replicated matrix of U2 (U2_rp = repmat(U2, 1, rk(1)))
%       rk    - Rank vector [size(B,3), size(U1,2), size(U2,2)] containing 
%               core tensor and basis matrix ranks
%       N     - Size of the first dimension of U1 and U2 
%               (N = size(U1,1) = size(U2,1))
%
%   Outputs:
%       U12 - Contracted parent basis matrix of size N x rk(1)

    % Perform element-wise multiplication of U12 and U2_rp
    % U12 is U1 * reshape(B, rk(1), []), and U2_rp is repmat(U2, 1, rk(1))
    % Resulting size: N x rk(2) x rk(1)
    U12   = U12.*U2_rp;

    % Reshape the result to a 3D tensor for summation
    % Size: N x rk(3) x rk(1), where rk(3) is size(U2,2)
    U12   = reshape(U12,N,rk(3),rk(1));

    % Sum along the second dimension (rk(3)) to contract the tensor
    % Resulting size: N x rk(1), where rk(1) is size(B,3)
    U12   = reshape(sum(U12,2),N,rk(1));

end