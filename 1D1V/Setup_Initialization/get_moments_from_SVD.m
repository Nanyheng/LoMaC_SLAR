function [rho, J, K] = get_moments_from_SVD(U,S,V,grid)

    rho = (U*sum(S.*V',2))*grid.h_mesh(2);
    J   = U*(S.*(V'*grid.v))*grid.h_mesh(2);
    K   = 0.5*U*(S.*(V'*grid.v.^2))*grid.h_mesh(2);

end