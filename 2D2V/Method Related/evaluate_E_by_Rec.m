function E_val = evaluate_E_by_Rec(E_field, coor, x_extend, dom_min, h_mesh, n_ghost, N)
%EVALUATE_E_BY_REC Reconstruct electric field values at arbitrary physical 
%coordinates from HT-represented electric field data.
%
%   This function evaluates the electric field components E₁, E₂ at
%   N arbitrary physical coordinates in space, given by the input `coor`,
%   using the HT-represented field data (E_field) at time tⁿ.
%
%   Inputs:
%       E_field  - 1×2 cell array of electric field components at tⁿ,
%                  each given as an HTD of a 2D tensor at cell centers
%       coor     - N×2 array of spatial coordinates (x, y) to evaluate
%       x_extend - 1×2 cell array containing extended grids (with ghost
%                  cells) in x, y directions
%       dom_min  - 1×2 vector of domain lower bounds in x, y
%       h_mesh   - 1×2 vector of grid spacings in x, y
%       n_ghost  - number of ghost cells included in each direction
%       N        - number of points to evaluate
%
%   Output:
%       E_val    - N×2 array, where each row contains the reconstructed
%                  electric field vector [E₁, E₂] at the corresponding
%                  physical coordinate in `coor`

    % Compute integer grid indices
    id_ = ceil((coor - dom_min) ./ h_mesh);  

    % Compute normalized local coordinates (xi) in each direction
    xi_x  = (coor(:,1) - x_extend{1}(id_(:,1)+n_ghost,1)) / h_mesh(1);
    xi_y  = (coor(:,2) - x_extend{2}(id_(:,2)+n_ghost,1)) / h_mesh(2);

    % Determine stencil indices for interpolation
    idx_s  = [x_extend{1}(id_(:,1)-1+n_ghost,2), x_extend{1}(id_(:,1)+n_ghost,2), x_extend{1}(id_(:,1)+1+n_ghost,2)];
    idy_s  = [x_extend{2}(id_(:,2)-1+n_ghost,2), x_extend{2}(id_(:,2)+n_ghost,2), x_extend{2}(id_(:,2)+1+n_ghost,2)];

    % Specify node indices
    dim2ind = E_field{1}.tree.dim2ind;
    sg_1    = dim2ind(1);
    sg_2    = dim2ind(2);

    % Evaluate stencil points and perform reconstruction
    % The following part of the code is left without comments for the same 
    % reason as in sl_local_2d2v.
    E_val = zeros(N,2);
    for d = 1: 2
        Ux_E_l = E_field{d}.U{sg_1}(idx_s(:,1),:)*E_field{d}.B{1};
        Ux_E_c = E_field{d}.U{sg_1}(idx_s(:,2),:)*E_field{d}.B{1};
        Ux_E_r = E_field{d}.U{sg_1}(idx_s(:,3),:)*E_field{d}.B{1};

        Uy_E_l = E_field{d}.U{sg_2}(idy_s(:,1),:);
        Uy_E_c = E_field{d}.U{sg_2}(idy_s(:,2),:);
        Uy_E_r = E_field{d}.U{sg_2}(idy_s(:,3),:);

        E_c   = sum(Ux_E_c.*Uy_E_c,2);
        E_l_x = sum(Ux_E_l.*Uy_E_c,2);
        E_r_x = sum(Ux_E_r.*Uy_E_c,2);
        E_l_y = sum(Ux_E_c.*Uy_E_l,2);
        E_r_y = sum(Ux_E_c.*Uy_E_r,2);

        E_co_xy = 0.25*sum((Ux_E_r-Ux_E_l).*(Uy_E_r-Uy_E_l),2);
        E_co_x  = 0.5*(E_r_x - E_l_x);
        E_co_y  = 0.5*(E_r_y - E_l_y);
        E_co_x_square = 0.5*(E_r_x + E_l_x) - E_c;
        E_co_y_square = 0.5*(E_r_y + E_l_y) - E_c;

        E_val(:,d) = real(E_c + E_co_x.*xi_x + E_co_y.*xi_y + E_co_x_square.*xi_x.*xi_x + ...
          E_co_xy.*xi_x.*xi_y + E_co_y_square.*xi_y.*xi_y);
    end
end