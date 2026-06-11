function div_f = div_f_2d_4th_central(f, hx, hy)
%DIV_F_2D_4TH_CENTRAL  Compute the 2D divergence using 4th-order central differences.
%
%   div_f = DIV_F_2D_4TH_CENTRAL(f, hx, hy) computes the divergence of a
%   two-dimensional vector field
%
%       f = (f_x, f_y)
%
%   using fourth-order accurate central finite difference schemes on a
%   uniform Cartesian grid.
%
%   The divergence is defined as
%
%       ∇·f = ∂f_x/∂x + ∂f_y/∂y.
%
%   Each partial derivative is approximated by the 4th-order central
%   difference formula
%
%       f'(x_i) ≈ ( f_{i-2} - 8 f_{i-1} + 8 f_{i+1} - f_{i+2} ) / (12 h),
%
%   which has a truncation error of O(h^4).
%
%   -------------------------------------------------------------------------
%   Boundary conditions:
%   -------------------------------------------------------------------------
%   Periodic boundary conditions are implicitly assumed in both spatial
%   directions via the use of CIRCshift inside DF_4TH_CENTRAL.
%
%   -------------------------------------------------------------------------
%   Inputs:
%   -------------------------------------------------------------------------
%   f  : cell array of length 2
%        f{1} = f_x, x-component of the vector field
%        f{2} = f_y, y-component of the vector field
%
%   hx : scalar
%        Grid spacing in the x-direction.
%
%   hy : scalar
%        Grid spacing in the y-direction.
%
%   -------------------------------------------------------------------------
%   Output:
%   -------------------------------------------------------------------------
%   div_f : array
%           Numerical approximation of the divergence ∇·f on the grid.
%
% =========================================================================

    % x-direction derivative: ∂f_x / ∂x
    div_f_x = df_4th_central(f{1}, hx);

    % y-direction derivative: ∂f_y / ∂y
    % Transpose is used so that differentiation is applied along the
    % first dimension inside DF_4TH_CENTRAL
    div_f_y = df_4th_central(f{2}.', hy);
    div_f_y = div_f_y.';

    % Divergence: ∇·f = ∂f_x/∂x + ∂f_y/∂y
    div_f = div_f_x + div_f_y;

end
