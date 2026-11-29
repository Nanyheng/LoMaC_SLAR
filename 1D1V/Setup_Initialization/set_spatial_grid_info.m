function grid = set_spatial_grid_info(cfg, grid)

% -------------------------------------------------------------------------
% Set problem-dependent parameters
%   k    : fundamental wave number in x
%   vmax : maximum velocity magnitude
% -------------------------------------------------------------------------
if cfg.prob_num == 1 || cfg.prob_num == 2
    grid.k    = 0.5;       % Wave number for Landau damping problems
    grid.vmax = 2*pi;     % Velocity domain half-width
elseif cfg.prob_num == 3
    grid.k    = 0.2;       % Two-stream instability
    grid.vmax = 8;
elseif cfg.prob_num == 4
    grid.k    = 0.3;       % Bump-on-tail instability
    grid.vmax = 13;
end

% -------------------------------------------------------------------------
% Define computational domain bounds
%   Dimension 1: physical space x (periodic)
%   Dimension 2: velocity space v
% -------------------------------------------------------------------------
grid.dom_min = zeros(1,2);
grid.dom_max = zeros(1,2);

grid.dom_min(1) = 0;
grid.dom_max(1) = 2*pi / grid.k;   % One spatial period
if cfg.prob_num == 4
    grid.dom_max(1) = 3*grid.dom_max(1); % Three-period bump-on-tail test
end

grid.dom_min(2) = -grid.vmax;
grid.dom_max(2) =  grid.vmax;

% -------------------------------------------------------------------------
% Compute domain length and mesh spacing
% -------------------------------------------------------------------------
grid.dom_len = grid.dom_max - grid.dom_min;   % Domain length [Lx, Lv]
grid.h_mesh  = grid.dom_len ./ grid.N_mesh;   % Mesh size [hx, hv]

% -------------------------------------------------------------------------
% Construct cell-centered physical grids
%   x_i = x_min + (i-1/2)*hx
%   v_j = v_min + (j-1/2)*hv
% -------------------------------------------------------------------------
grid.x = grid.h_mesh(1) * (1:grid.N_mesh(1))' ...
         - 0.5 * grid.h_mesh(1) + grid.dom_min(1);

grid.v = grid.h_mesh(2) * (1:grid.N_mesh(2))' ...
         - 0.5 * grid.h_mesh(2) + grid.dom_min(2);

% These are used for LoMaC
grid.vp      = max(grid.v, 0);
grid.vm      = min(grid.v, 0);
grid.vp(:,2) = grid.vp(:,1).^2;
grid.vm(:,2) = grid.vm(:,1).^2;
grid.vp(:,3) = 0.5*grid.vp(:,1).^3;
grid.vm(:,3) = 0.5*grid.vm(:,1).^3;

% -------------------------------------------------------------------------
% Allocate extended grids for ghost cells
%
%   The extended grids store:
%     column 1 : physical coordinate value
%     column 2 : corresponding index in the physical grid
% -------------------------------------------------------------------------
grid.x_extend = zeros(grid.N_mesh(1) + 2*grid.n_ghost, 2);
grid.v_extend = zeros(grid.N_mesh(2) + 2*grid.n_ghost, 2);

% -------------------------------------------------------------------------
% Fill extended grid coordinates (including ghost cells)
% -------------------------------------------------------------------------
grid.x_extend(:,1) = grid.h_mesh(1) * ...
    (1-grid.n_ghost : grid.N_mesh(1)+grid.n_ghost)' ...
    - 0.5 * grid.h_mesh(1) + grid.dom_min(1);

grid.v_extend(:,1) = grid.h_mesh(2) * ...
    (1-grid.n_ghost : grid.N_mesh(2)+grid.n_ghost)' ...
    - 0.5 * grid.h_mesh(2) + grid.dom_min(2);

% -------------------------------------------------------------------------
% Interior (physical) grid indices
% -------------------------------------------------------------------------
grid.x_extend(grid.n_ghost+1 : grid.N_mesh(1)+grid.n_ghost, 2) = ...
    (1:grid.N_mesh(1))';

grid.v_extend(grid.n_ghost+1 : grid.N_mesh(2)+grid.n_ghost, 2) = ...
    (1:grid.N_mesh(2))';

% -------------------------------------------------------------------------
% Right ghost cells
%   - x direction: periodic wrapping
%   - v direction: clamp to last physical index
% -------------------------------------------------------------------------
grid.x_extend(grid.N_mesh(1)+grid.n_ghost+1:end, 2) = ...
    (1:grid.n_ghost)';

grid.v_extend(grid.N_mesh(2)+grid.n_ghost+1:end, 2) = ...
    grid.N_mesh(2);

% -------------------------------------------------------------------------
% Left ghost cells
%   - x direction: periodic wrapping
%   - v direction: clamp to first physical index
% -------------------------------------------------------------------------
grid.x_extend(1:grid.n_ghost, 2) = ...
    (grid.N_mesh(1)-grid.n_ghost+1 : grid.N_mesh(1))';

grid.v_extend(1:grid.n_ghost, 2) = 1;

% -------------------------------------------------------------------------
% Fourier wave numbers for spectral Poisson solver
% -------------------------------------------------------------------------
grid.kx = (2*pi / grid.dom_len(1)) * fftfreq(grid.N_mesh(1));

end


function [k] = fftfreq(n)
% Returns the Discrete Fourier Transform sample frequencies.
% The returned frequencies can be scaled and used for differentiation.
%
% We only need to consider two cases: (1) n is even and (2) n is odd.

    if mod(n,2) == 0
        k = [0:(n/2-1) -n/2:-1]';
    else
        k = [0:(n-1)/2 -(n-1)/2:-1]';
    end

end
