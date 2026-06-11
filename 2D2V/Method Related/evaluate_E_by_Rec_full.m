function E_val = evaluate_E_by_Rec_full(E_field, coor, x_extend, dom_min, h_mesh, n_ghost, N)
%EVALUATE_E_BY_REC Reconstruct electric field values at arbitrary physical 
%coordinates 

    % Compute integer grid indices
    id_ = ceil((coor - dom_min) ./ h_mesh);  

    % Compute normalized local coordinates (xi) in each direction
    xi_x  = (coor(:,1) - x_extend{1}(id_(:,1)+n_ghost,1)) / h_mesh(1);
    xi_y  = (coor(:,2) - x_extend{2}(id_(:,2)+n_ghost,1)) / h_mesh(2);

    % Determine stencil indices for interpolation
    idx_s  = [x_extend{1}(id_(:,1)-1+n_ghost,2), x_extend{1}(id_(:,1)+n_ghost,2), x_extend{1}(id_(:,1)+1+n_ghost,2)];
    idy_s  = [x_extend{2}(id_(:,2)-1+n_ghost,2), x_extend{2}(id_(:,2)+n_ghost,2), x_extend{2}(id_(:,2)+1+n_ghost,2)];

    wx  = [0.5*xi_x.*(xi_x - 1), 1 - xi_x.^2, 0.5*xi_x.*(xi_x + 1)];
    wy  = [0.5*xi_y.*(xi_y - 1), 1 - xi_y.^2, 0.5*xi_y.*(xi_y + 1)];

    % Evaluate stencil points and perform reconstruction
    E_val   = zeros(N,2);
    E_      = zeros(N,9);
    for d = 1: 2
        E_(:,1) = wx(:,2).*wy(:,2).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,2),idy_s(:,2)));
        E_(:,2) = wx(:,1).*wy(:,2).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,1),idy_s(:,2)));
        E_(:,3) = wx(:,3).*wy(:,2).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,3),idy_s(:,2)));
        E_(:,4) = wx(:,2).*wy(:,1).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,2),idy_s(:,1)));
        E_(:,5) = wx(:,2).*wy(:,3).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,2),idy_s(:,3)));

        E_(:,6)  = wx(:,1).*wy(:,1).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,1),idy_s(:,1)));
        E_(:,7)  = wx(:,3).*wy(:,3).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,3),idy_s(:,3)));
        E_(:,8)  = wx(:,1).*wy(:,3).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,1),idy_s(:,3)));
        E_(:,9)  = wx(:,3).*wy(:,1).*E_field{d}(sub2ind(size(E_field{d}),idx_s(:,3),idy_s(:,1)));

        E_val(:,d) = sum(E_,2);
    end
end