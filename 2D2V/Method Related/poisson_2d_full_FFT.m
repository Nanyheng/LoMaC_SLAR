function phi = poisson_2d_full_FFT(grid, rho)
%POISSON_2D_FULL_FFT  Solve Poisson equation using FFT and compute electric field.
%
%   phi = POISSON_2D_FULL_FFT(grid, rho) solves the Poisson equation
%
%       -Δφ = ρ
%
%   on a periodic spatial domain using a Fourier spectral method.
%
%   The solution is obtained entirely in Fourier space via FFTs, making this
%   routine suitable for uniform Cartesian grids with periodic boundary
%   conditions.
%
%   -------------------------------------------------------------------------
%   Periodic solvability condition:
%   -------------------------------------------------------------------------
%   For periodic boundary conditions, the Poisson equation admits a solution
%   only if the right-hand side satisfies the compatibility condition
%
%       ∫_Ω ρ(x) dx = 0.
%
%   This condition is enforced numerically by subtracting the spatial average
%   (mean value) of ρ before solving the equation.
%
%   -------------------------------------------------------------------------
%   Inputs:
%   -------------------------------------------------------------------------
%   grid : struct
%       Grid structure containing:
%         - dom_len  : domain length in each spatial direction
%         - h_mesh   : grid spacing in each direction
%         - N_mesh   : number of grid points in each direction
%         - x_modes  : indices of spatial dimensions
%         - kx       : cell array of Fourier wave numbers in each direction
%
%   rho : array
%       Discrete charge density defined on the spatial grid.
%
%   -------------------------------------------------------------------------
%   Outputs:
%   -------------------------------------------------------------------------
%   phi : array
%       Electric potential φ obtained by solving the Poisson equation.
%
% =========================================================================

    %% Enforce solvability condition: zero-mean charge density
    % Compute total domain volume
    vol = prod(grid.dom_len);

    % Compute spatial average of rho
    mu  = sum(rho(:)) * prod(grid.h_mesh(grid.x_modes)) / vol;

    % Subtract mean to ensure ∫ rho dx = 0
    rho = rho - mu;

    %% Forward FFT of charge density
    % Apply FFT successively in each spatial direction
    rho_hat_x = fft(rho, grid.N_mesh(grid.x_modes(1)), 1);
    rho_hat   = fft(rho_hat_x, grid.N_mesh(grid.x_modes(2)), 2);

    %% Solve Poisson equation in Fourier space
    % In Fourier space:  φ̂(k) = ρ̂(k) / |k|^2,  for k ≠ 0
    one_over_k_sum_square      = grid.kx{1}.^2 + (grid.kx{2}.^2).';
    
    % Temporary regularization of zero mode to avoid division by zero
    one_over_k_sum_square(1,1) = 1;

    % Compute Fourier coefficients of potential
    phi_hat      = rho_hat ./ one_over_k_sum_square;

    % Enforce zero-mean potential (remove k = 0 mode)
    phi_hat(1,1) = 0;

    %% Inverse FFT to obtain potential in physical space
    phi = ifft(phi_hat, grid.N_mesh(grid.x_modes(1)), 1);
    phi = real(ifft(phi, grid.N_mesh(grid.x_modes(2)), 2));

end
