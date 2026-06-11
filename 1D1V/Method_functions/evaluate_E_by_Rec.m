function E_val = evaluate_E_by_Rec(E, x_star, grid)

    % ---------------------------------------------------------
    % Step 1: find the integer cell index of x_star
    % (zero-based offset from grid.dom_min, scaled by grid.h_mesh(1))
    id = ceil( (x_star - grid.dom_min(1)) / grid.h_mesh(1) );

    % Step 2: compute normalized local coordinate within the cell
    % relative to the left cell boundary
    xi = (x_star - grid.x_extend(grid.n_ghost + id,1)) / grid.h_mesh(1);

    % Step 3: collect stencil indices for reconstruction
    idx_s = [grid.x_extend(id-1+grid.n_ghost,2), ...
             grid.x_extend(id+  grid.n_ghost,2), ...
             grid.x_extend(id+1+grid.n_ghost,2)];

    % Step 4: quadratic reconstruction using neighboring values
    E_val = E(idx_s(:,2)) ...
          + xi .* (E(idx_s(:,3)) - E(idx_s(:,1))) / 2 ...
          + xi.^2 .* ( 0.5*(E(idx_s(:,3)) + E(idx_s(:,1))) - E(idx_s(:,2)) );

end
