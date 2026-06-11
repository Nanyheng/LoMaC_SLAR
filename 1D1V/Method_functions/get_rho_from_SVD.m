function [rho, J, K] = get_rho_from_SVD(grid,U,S,V)

    rho = (U*sum(S.*V',2))*grid.h_mesh(2);

end