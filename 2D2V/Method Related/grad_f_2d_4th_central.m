function grad_f = grad_f_2d_4th_central(f, hx, hy)
%GRAD_F_2D_4TH_CENTRAL  Compute the 2D gradient using 4th-order central differences.
%
%   grad_f = GRAD_F_2D_4TH_CENTRAL(f, hx, hy) computes the spatial gradient
%   of a scalar field f(x,y) on a uniform Cartesian grid using a fourth-order
%   accurate central finite difference scheme.
%
%   The gradient is defined as
%
%       ∇f = ( ∂f/∂x , ∂f/∂y ).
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
%   f  : array
%        Discrete values of a scalar field f(x,y) sampled on a 2D grid.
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
%   grad_f : cell array of length 2
%            grad_f{1} = ∂f/∂x
%            grad_f{2} = ∂f/∂y
%
% =========================================================================

    % Allocate output cell array
    grad_f = cell(1,2);

    % x-direction derivative: ∂f / ∂x
    grad_f{1} = df_4th_central(f, hx);

    % y-direction derivative: ∂f / ∂y
    % Transpose is used so that differentiation is applied along the
    % first dimension inside DF_4TH_CENTRAL
    grad_f{2} = df_4th_central(f.', hy);
    grad_f{2} = grad_f{2}.';

end
