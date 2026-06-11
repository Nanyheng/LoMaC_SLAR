function E_field = get_E_field_FFT(cfg,grid,rho)
%GET_E_FIELD_FFT Compute the electric field E₁, E₂ (and E₃ for 3D) by solving the Poisson 
% equation -Δφ = ρ and computing E = -∇φ using the FFT.

% Note: For periodic problems, we have a solvability condition 
% requiring the domain average of ρ to be zero. This is enforced by subtracting 
% the mean value μ:
%     ρ := ρ - μ,
% where μ is the domain average of ρ computed using total mass and grid spacing.

    % Enforce sovability condition
    mu  = 1./prod(grid.dom_len)*compute_tmass_from_rho(grid,rho);
    rho = ht.add_scalar(rho,-mu);

    % Apply FFT to the bases of \rho
    tree = rho.tree;
    D    = tree.orders(1);
    for d = 1: D
        node        = tree.dim2ind(d);
        rho.U{node} = fft(rho.U{node}, tree.modesizes(d), 1);
    end
    
    % Construct the function handle for solving Δφ = ρ in the frequency domain
    if D == 2
        data = @(i,j) phi_hat_fnc(rho,grid.kx,D,i,j); % 2d case
    else
        data = @(i,j,k) phi_hat_fnc(rho,grid.kx,D,i,j,k); % 3d case
    end
    
    % Construct φ̂  in HT format using the function handle and prescribed
    % truncation settings (via HTACA)
    phi_hat = ht.HTACA(data,cfg.ht.tree_2d,1e-8, cfg.trunc.tol_ratio, cfg.trunc.min_rank_2d, cfg.trunc.max_rank_2d);

    % Apply inverse FFT to the bases of \hat{\phi} and recover \phi
    phi = phi_hat;
    for d = 1: D
        node = tree.dim2ind(d);
        phi.U{node} = ifft(phi_hat.U{node}, tree.modesizes(d), 1);
    end

    % Compute E₁, E₂ (, E₃) as the inverse FFT of i·k·φ̂  in each direction
    E_field = cell(1,D);
    E_field = cellfun(@(x) phi, E_field, 'UniformOutput', false);
    for d = 1: D
        node = tree.dim2ind(d);
        E_field{d}.U{node} = ifft(phi_hat.U{node}.*(-1i*grid.kx{d}), tree.modesizes(d), 1);
    end

end

function value = phi_hat_fnc(rho,k_fre,D,varargin)
%PHI_HAT_FNC Compute φ̂ = ρ̂ / (k₁² + k₂² + ⋯) in frequency space for Poisson solver.
%
%   This function evaluates the right-hand side in Fourier space:
%     φ̂(k) = ρ̂(k) / (k₁² + k₂² + ⋯)
%   with zero padding at k = 0 to enforce solvability.

    index_len = [];
    K = 0;
    for d = 1: D
        % Verify the sizes of the input indices
        index_len = [index_len length(varargin{d})];

        % Form the denominator of 1./(kx^2 + ky^2 + kz^2)
        K = K + (k_fre{d}(varargin{d})).^2;
    end
    N = max(index_len);

    % Form 1./(kx^2 + ky^2 + kz^2) (when kx=ky=kz=0, this is set as 0)
    one_over_K = zeros(N,1);
    one_over_K(K>0) = 1./K(K>0);

    if sum(index_len > 1) == 1
        % Case 1: input indices are long a fiber
        value = one_over_K.*ht.evaluate_fiber(rho,varargin{:});
        return
    else
        % Case 2: input indices are not along a fiber
        varargin = cellfun(@(x) x.*ones(N,1), varargin, 'UniformOutput',false);
        value = one_over_K.*ht.evaluate_index(rho,varargin{:});
    end
end