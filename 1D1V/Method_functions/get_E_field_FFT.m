function E = get_E_field_FFT(grid, rho)

% 1. Remove mean to ensure zero average charge (compatibility condition)
rhof          = rho - sum(rho)/grid.N_mesh(1);        

% 2. Fourier transform of charge density
rho_hat       = fft(rhof);

% 3. Initialize Fourier coefficients of E
E_hat         = zeros(size(rho));

% 4. Compute Ê(k) for nonzero modes
%    Formula: Ê(k) = ρ̂ (k) / (i*k)
E_hat(grid.kx ~= 0) = rho_hat(grid.kx ~= 0) ./ (1i*grid.kx(grid.kx ~= 0));

% 5. Inverse FFT and take the real part (imag part is numerical noise)
E             = real(ifft(E_hat));

end
