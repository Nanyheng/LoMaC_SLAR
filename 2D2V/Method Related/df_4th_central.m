function df = df_4th_central(w, hx)
%DF_4TH_CENTRAL  Compute the first derivative using a 4th-order central difference scheme.
%
%   df = DF_4TH_CENTRAL(w, hx) computes the first spatial derivative of a
%   discrete function w defined on a uniform grid with spacing hx, using
%   a fourth-order accurate central finite difference formula.
%
%   The numerical differentiation formula is
%
%       f'(x_i) ≈ ( f_{i-2} - 8 f_{i-1} + 8 f_{i+1} - f_{i+2} ) / (12 h),
%
%   which has a truncation error of O(h^4).
%
%   Boundary treatment:
%   -------------------
%   This implementation uses MATLAB's CIRCshift function to shift the
%   vector w, which implicitly assumes periodic boundary conditions.
%   That is, values outside the domain are wrapped around from the
%   opposite side.
%
%   Inputs:
%   -------
%   w  : vector (or array)
%        Discrete values of the function sampled on a uniform grid.
%
%   hx : scalar
%        Grid spacing.
%
%   Output:
%   -------
%   df : vector (or array)
%        Numerical approximation of the first derivative dw/dx,
%        with fourth-order accuracy in space.
%
% *************************************************************************

% Shifted vectors corresponding to neighboring grid points
%   wmm : w_{i-2}
%   wm  : w_{i-1}
%   wp  : w_{i+1}
%   wpp : w_{i+2}
wmm = circshift(w,  2);
wm  = circshift(w,  1);
wp  = circshift(w, -1);
wpp = circshift(w, -2);

% Fourth-order central finite difference approximation
df = (wmm - 8*wm + 8*wp - wpp) / (12*hx);

end
