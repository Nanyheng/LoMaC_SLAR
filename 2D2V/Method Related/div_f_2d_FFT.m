function div_f = div_f_2d_FFT(f, hx, hy)
%DIV_F_2D_FFT  Compute 2D divergence using FFT (spectral derivative).
%
%   div_f = DIV_F_2D_FFT(f, hx, hy) computes
%       div_f = d(fx)/dx + d(fy)/dy
%   on a periodic uniform grid using Fourier spectral differentiation.
%
%   Assumptions:
%   - periodic BCs in both x and y
%   - uniform grid spacing hx, hy
%   - domain lengths: Lx = Nx*hx, Ly = Ny*hy
%
%   Input:
%   - f  : cell(1,2), f{1}=fx (Nx-by-Ny), f{2}=fy (Nx-by-Ny)
%   - hx : grid spacing in x
%   - hy : grid spacing in y
%
%   Output:
%   - div_f : Nx-by-Ny array

    fx = f{1};
    fy = f{2};

    [Nx, Ny] = size(fx);
    if ~isequal(size(fy), [Nx, Ny])
        error('div_f_2d_FFT: fx and fy must have the same size.');
    end

    Lx = Nx * hx;
    Ly = Ny * hy;

    kx = (2*pi/Lx) * fftfreq(Nx);
    ky = (2*pi/Ly) * fftfreq(Ny);

    FX_hat = fft2(fx);
    FY_hat = fft2(fy);

    KX = kx(:);       % Nx-by-1
    KY = ky(:).';     % 1-by-Ny

    div_hat = (1i * KX) .* FX_hat + (1i * KY) .* FY_hat;
    div_f = real(ifft2(div_hat));
end

% ------------------------- helper -------------------------
function k = fftfreq(N)
    if mod(N,2) == 0
        k = [0:(N/2), (-(N/2-1)):-1];
    else
        k = [0:((N-1)/2), (-(N-1)/2):-1];
    end
end