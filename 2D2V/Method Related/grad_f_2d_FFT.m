function grad_f = grad_f_2d_FFT(f, hx, hy)
%GRAD_F_2D_FFT  Compute 2D gradient using FFT (spectral derivative).
%
%   grad_f = GRAD_F_2D_FFT(f, hx, hy) computes
%       grad_f{1} = df/dx,  grad_f{2} = df/dy
%   on a periodic uniform grid using Fourier spectral differentiation.
%
%   Assumptions:
%   - periodic BCs in both x and y
%   - uniform grid spacing hx, hy
%   - domain lengths: Lx = Nx*hx, Ly = Ny*hy
%
%   Input:
%   - f  : Nx-by-Ny array (scalar field)
%   - hx : grid spacing in x
%   - hy : grid spacing in y
%
%   Output:
%   - grad_f : cell(1,2), {df/dx, df/dy}

    [Nx, Ny] = size(f);
    Lx = Nx * hx;
    Ly = Ny * hy;

    % wave numbers (MATLAB FFT ordering): [0,1,...,N/2,-N/2+1,...,-1] for even N
    kx = (2*pi/Lx) * fftfreq(Nx);
    ky = (2*pi/Ly) * fftfreq(Ny);

    % 2D FFT
    f_hat = fft2(f);

    % build 2D wave-number grids via implicit expansion
    KX = kx(:);       % Nx-by-1
    KY = ky(:).';     % 1-by-Ny

    % spectral derivatives: d/dx <-> i*kx, d/dy <-> i*ky
    dfdx_hat = (1i * KX) .* f_hat;
    dfdy_hat = (1i * KY) .* f_hat;

    dfdx = ifft2(dfdx_hat);
    dfdy = ifft2(dfdy_hat);

    grad_f = cell(1,2);
    grad_f{1} = real(dfdx);
    grad_f{2} = real(dfdy);
end

% ------------------------- helper -------------------------
function k = fftfreq(N)
%FFTFREQ  Return FFT wave-number indices compatible with MATLAB fft ordering.
%   k = [0,1,2,...,N/2,-N/2+1,...,-1] (even N)
%   k = [0,1,2,...,(N-1)/2,-(N-1)/2,...,-1] (odd N)

    if mod(N,2) == 0
        k = [0:(N/2), (-(N/2-1)):-1];
    else
        k = [0:((N-1)/2), (-(N-1)/2):-1];
    end
end