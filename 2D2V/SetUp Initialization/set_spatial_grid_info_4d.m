function grid = set_spatial_grid_info_4d(cfg, grid)


% Set problem-specific parameters
if cfg.prob_num == 1
    grid.k    = 0.2; % Wave number or scaling parameter for spatial domain
    grid.vmax = 8;   % Maximum velocity in v1 and v2 directions
elseif cfg.prob_num == 2
    grid.k    = 0.3;
    grid.vmax = 13;
end

% Set the total number of dimensions
grid.d  = 4;
grid.d_x = 2;
grid.d_v = 2;

% Define computational domain bounds
grid.dom_min = zeros(1,grid.d);
grid.dom_max = zeros(1,grid.d);
grid.dom_min(grid.x_modes) = 0;
grid.dom_max(grid.x_modes) = 2*pi/grid.k;
grid.dom_min(grid.v_modes) = -grid.vmax;
grid.dom_max(grid.v_modes) = grid.vmax;

% Compute domain length and grid spacing
grid.dom_len = grid.dom_max - grid.dom_min;  % Total length in each direction
grid.h_mesh  = grid.dom_len ./ grid.N_mesh;  % Grid step size in each dimension

grid.NxNy = prod(grid.N_mesh(grid.x_modes));

% Generate uniform grid points (centered at cell centers)
grid.x = cell(1,2);
for d = 1: grid.d_x
    grid.x{d} = grid.h_mesh(grid.x_modes(d)) * (1:grid.N_mesh(grid.x_modes(d)))' - 0.5 * grid.h_mesh(grid.x_modes(d)) + grid.dom_min(grid.x_modes(d));
    grid.v{d} = grid.h_mesh(grid.v_modes(d)) * (1:grid.N_mesh(grid.v_modes(d)))' - 0.5 * grid.h_mesh(grid.v_modes(d)) + grid.dom_min(grid.v_modes(d));
end

for d = 1: grid.d_v
    grid.vp{d} = zeros(grid.N_mesh(grid.v_modes(d)),3);
    grid.vm{d} = zeros(grid.N_mesh(grid.v_modes(d)),3);

    grid.vp{d}(:,1) = max(grid.v{d},0);
    grid.vm{d}(:,1) = min(grid.v{d},0);

    grid.vp{d}(:,2) = grid.vp{d}(:,1).^2;
    grid.vm{d}(:,2) = grid.vm{d}(:,1).^2;

    grid.vp{d}(:,3) = grid.vp{d}(:,1).*grid.vp{d}(:,2);
    grid.vm{d}(:,3) = grid.vm{d}(:,1).*grid.vm{d}(:,2);
end

if grid.d_v == 2
    hv1 = grid.h_mesh(grid.v_modes(1));
    hv2 = grid.h_mesh(grid.v_modes(2));
    grid.KFVS.F_list = cell(5,4);
    
    grid.KFVS.F_list{1,1} = {@(x) hv1*sum(x.*grid.vp{1}(:,1),1), @(x) hv2*sum(x,1)};
    grid.KFVS.F_list{1,2} = {@(x) hv1*sum(x.*grid.vm{1}(:,1),1), @(x) hv2*sum(x,1)};
    grid.KFVS.F_list{1,3} = {@(x) hv1*sum(x,1), @(x) hv2*sum(x.*grid.vp{2}(:,1),1)};
    grid.KFVS.F_list{1,4} = {@(x) hv1*sum(x,1), @(x) hv2*sum(x.*grid.vm{2}(:,1),1)};

    grid.KFVS.F_list{2,1} = {@(x) hv1*sum(x.*grid.vp{1}(:,2),1), @(x) hv2*sum(x,1)};
    grid.KFVS.F_list{2,2} = {@(x) hv1*sum(x.*grid.vm{1}(:,2),1), @(x) hv2*sum(x,1)};
    grid.KFVS.F_list{2,3} = {@(x) hv1*sum(x.*grid.v{1},1), @(x) hv2*sum(x.*grid.vp{2}(:,1),1)};
    grid.KFVS.F_list{2,4} = {@(x) hv1*sum(x.*grid.v{1},1), @(x) hv2*sum(x.*grid.vm{2}(:,1),1)};

    grid.KFVS.F_list{3,1} = {@(x) hv1*sum(x.*grid.vp{1}(:,1),1), @(x) hv2*sum(x.*grid.v{2},1)};
    grid.KFVS.F_list{3,2} = {@(x) hv1*sum(x.*grid.vm{1}(:,1),1), @(x) hv2*sum(x.*grid.v{2},1)};
    grid.KFVS.F_list{3,3} = {@(x) hv1*sum(x,1), @(x) hv2*sum(x.*grid.vp{2}(:,2),1)};
    grid.KFVS.F_list{3,4} = {@(x) hv1*sum(x,1), @(x) hv2*sum(x.*grid.vm{2}(:,2),1)};

    grid.KFVS.F_list{4,1} = {@(x) 0.5*hv1*sum(x.*grid.vp{1}(:,3),1), @(x) hv2*sum(x,1)};
    grid.KFVS.F_list{4,2} = {@(x) 0.5*hv1*sum(x.*grid.vm{1}(:,3),1), @(x) hv2*sum(x,1)};
    grid.KFVS.F_list{4,3} = {@(x) 0.5*hv1*sum(x.*grid.vp{1}(:,1),1), @(x) hv2*sum(x.*grid.v{2}.^2,1)};
    grid.KFVS.F_list{4,4} = {@(x) 0.5*hv1*sum(x.*grid.vm{1}(:,1),1), @(x) hv2*sum(x.*grid.v{2}.^2,1)};

    grid.KFVS.F_list{5,1} = {@(x) 0.5*hv1*sum(x.*grid.v{1}.^2,1), @(x) hv2*sum(x.*grid.vp{2}(:,1),1)};
    grid.KFVS.F_list{5,2} = {@(x) 0.5*hv1*sum(x.*grid.v{1}.^2,1), @(x) hv2*sum(x.*grid.vm{2}(:,1),1)};
    grid.KFVS.F_list{5,3} = {@(x) 0.5*hv1*sum(x,1), @(x) hv2*sum(x.*grid.vp{2}(:,3),1)};
    grid.KFVS.F_list{5,4} = {@(x) 0.5*hv1*sum(x,1), @(x) hv2*sum(x.*grid.vm{2}(:,3),1)};
end

% Initialize extended grid arrays for ghost cells
grid.x_extend = cell(1,2); grid.v_extend = cell(1,2);
for d = 1: grid.d_x
    grid.x_extend{d} = zeros(grid.N_mesh(grid.x_modes(d)) + 2 * grid.n_ghost, 2);
    grid.v_extend{d} = zeros(grid.N_mesh(grid.v_modes(d)) + 2 * grid.n_ghost, 2);
end

% Extend spatial and velocity grids with ghost cells
for d = 1: grid.d_x
    grid.x_extend{d}(:,1) = grid.h_mesh(grid.x_modes(d)) * (1-grid.n_ghost : grid.N_mesh(grid.x_modes(d))+grid.n_ghost)' - 0.5 * grid.h_mesh(grid.x_modes(d)) + grid.dom_min(grid.x_modes(d));    
    grid.v_extend{d}(:,1) = grid.h_mesh(grid.v_modes(d)) * (1-grid.n_ghost : grid.N_mesh(grid.v_modes(d))+grid.n_ghost)' - 0.5 * grid.h_mesh(grid.v_modes(d)) + grid.dom_min(grid.v_modes(d));   
end

% Fill in interior indices (physical domain)
for d = 1: grid.d_x
    grid.x_extend{d}(grid.n_ghost+1 : grid.N_mesh(grid.x_modes(d))+grid.n_ghost, 2)  = (1:grid.N_mesh(grid.x_modes(d)))';
    grid.v_extend{d}(grid.n_ghost+1 : grid.N_mesh(grid.v_modes(d))+grid.n_ghost, 2)  = (1:grid.N_mesh(grid.v_modes(d)))';
end

% Fill in right ghost cells (beyond domain boundary)
for d = 1: grid.d_x
    grid.x_extend{d}(grid.N_mesh(grid.x_modes(d)) + grid.n_ghost + 1 : end, 2) = (1:grid.n_ghost)';
    grid.v_extend{d}(grid.N_mesh(grid.v_modes(d)) + grid.n_ghost + 1 : end, 2) = grid.N_mesh(grid.v_modes(d));  % Last velocity index repeated
end

% Fill in left ghost cells (before domain boundary)
for d = 1: grid.d_x
    grid.x_extend{d}(1:grid.n_ghost, 2) = (grid.N_mesh(grid.x_modes(d)) - grid.n_ghost + 1 : grid.N_mesh(grid.x_modes(d)))';
    grid.v_extend{d}(1:grid.n_ghost, 2) = 1;  % First velocity index repeated
end

% Create the arrays of fundamental frequencies
grid.kx = cell(1,grid.d_x);
for d = 1: grid.d_x
    grid.kx{d} = (2*pi/grid.dom_len(grid.x_modes(d)))*fftfreq(grid.N_mesh(grid.x_modes(d))); 
end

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
