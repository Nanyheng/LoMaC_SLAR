function [U_csv, E] = get_U_and_E_from_state(grid,U,S,V)

    rho = (U*sum(S.*V',2))*grid.h_mesh(2);
    J   = U*(S.*(V'*grid.v))*grid.h_mesh(2);
    K   = 0.5*U*(S.*(V'*grid.v.^2))*grid.h_mesh(2);

    E     = get_E_field_FFT(grid,rho);
    U_csv = [rho; J; K + 0.5*E.^2];

end