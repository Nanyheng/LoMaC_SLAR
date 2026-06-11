function SVD = aca_svd_matrix_forloop(data, Nr, Nc, opt)


    % --------------------------------------------
    % Required options
    % --------------------------------------------
    if ~isfield(opts, "tol_rel")
        error("aca_svd_matrix_forloop:MissingRequiredField", ...
              "opts.tol_rel is required.");
    end

    % --------------------------------------------
    % Optional options
    % --------------------------------------------
    if ~isfield(opts, "ACASVDratio")
        ACASVDratio = 1.;
    else
        ACASVDratio = opt.ACASVDratio;
    end

    if ~isfield(opts, "min_rank") || isempty(opts.max_rank_cur)
        max_rank = 1;
    else
        max_rank = opts.min_rank;
    end

    if ~isfield(opts, "max_rank") || isempty(opts.max_rank_cur)
        max_rank = min(Nr, Nc);
    else
        max_rank = opts.max_rank;
    end

    if ~isfield(opts, "sample_size_cur") || isempty(opts.sample_size_cur)
        sample_size = min([20, Nr, Nc]);
    else
        sample_size = opts.sample_size_cur;
    end

    if ~isfield(opts, "weights_cur") || isempty(opts.weights_cur)
        weights_r = ones(Nr,1) / Nr;
        weights_c = ones(Nc,1) / Nc;
    else
        weights_r = opts.weights_cur{1}(:);
        weights_c = opts.weights_cur{2}(:);
        weights_r = weights_r / sum(weights_r);
        weights_c = weights_c / sum(weights_c);
    end

    % -----------------------------
    % Initialize CUR decomposition
    % -----------------------------
    CUR_info.Ej    = []; % Column fibers (full residual columns)
    CUR_info.delta = []; % Scaling factors (1 / pivot values)
    CUR_info.Ei    = []; % Row fibers (stacked as rows)
    I = [];              % Selected row indices
    J = [];              % Selected column indices

    % -----------------------------
    % ACA iteration setup
    % -----------------------------
    k      = 1;
    pivot  = inf;
    tol    = ACASVDratio * opt.tol_rel; % will be rescaled after the first pivot
    min_rank_ACA = min([2*min_rank, Nr, Nc]);
    max_rank_ACA = min([2*max_rank, Nr, Nc]);

    % -----------------------------
    % Preallocation for intermediate variables
    % -----------------------------
    sample_errs = zeros(sample_size,1); % This stores the residual values of the initial sampling
    err_row     = zeros(1,Nc); % This stores the residual values of the first selected row
    Ej_         = zeros(Nr,1); % This stores the selected residual column for each iteration
    Ei_         = zeros(1,Nc); % This stores the selected residual row    for each iteration

    % -----------------------------
    % ACA main loop
    % -----------------------------
    while abs(pivot) > tol || k < min_rank_ACA
        % (1) Randomly sample candidate row and column indices
        I_sample = weighted_random_sample(1, Nr, weights_r, I, sample_size);
        J_sample = weighted_random_sample(1, Nc, weights_c, J, sample_size);

        % (2) Compute residual errors on sampled block
        for k = 1: sample_size
            sample_errs(k) = abs(data(I_sample(k), J_sample(k)) - get_cur_value(CUR_info, I_sample(k), J_sample(k)));
        end

        % Find index of largest error among samples
        [~, ind] = max(sample_errs(:));
        i_star = I_sample(ind);
        j_star = J_sample(ind);

        % (3) Fix i_star, refine pivot by scanning entire row
        for j = 1: Nc
            err_row(j) = data(i_star, j) - get_cur_value(CUR_info, i_star, j);
        end
        [~, j_star] = max(abs(err_row));

        % (4) Build column residual fiber Ej_ at j_star
        for i = 1: Nr
            Ej_(i) = data(i, j_star) - get_cur_value(CUR_info, i, j_star);
        end
        [~, i_star] = max(abs(Ej_)); % update i_star to max location in Ej_

        % (5) Build row residul fiber Ei_ at updated i_star
        for j = 1: Nc
            Ei_(j) = data(i_star, j) - get_cur_value(CUR_info, i_star, j);
        end

        % (6) Compute pivot value at (i_star, j_star)
        pivot = data(i_star, j_star) - get_cur_value(i_star, j_star);
        sgn = sign(pivot); sgn(pivot == 0) = 1;
        pivot = pivot + sgn*1e-15;

        % (7) Update CUR factors with new rank-1 correction
        CUR_info.delta = [CUR_info.delta, 1./pivot];
        CUR_info.Ej    = [CUR_info.Ej, Ej_];
        CUR_info.Ei    = [CUR_info.Ei; Ei_];
        I = [I, i_star];
        J = [J, j_star];

        % Scale tolerance after the first pivot
        if k == 1
            tol = opt.tol_rel * abs(pivot);
        end

        % Stop if maximum ACA rank is reached
        if k >= max_rank_ACA
            break
        end
        k = k + 1;
    end

    % -----------------------------
    % SVD truncation of CUR
    % -----------------------------
    [SVD.U, SVD.S, SVD.V] = svd_truncate_cur(CUR_info, opt);
    SVD.r_SVD = length(SVD.S);
    SVD.r_ACA = length(I);
    SVD.I     = I;
    SVD.J     = J;

    % ======================================================================
    % Nested helper functions
    % ======================================================================

    function value = get_cur_value(CUR_info, i, j)
    %GET_CUR_VALUE  Evaluate CUR approximation at entries (i,j).
    %   Allows i and/or j to be vectors. Computes
    %       A_approx(i,j) = sum_t delta(t) * Ej(i,t) * Ei(t,j)
    %   Returns a block of values matching the shape of (i,j).
        if ~isempty(CUR_info.delta)
            value = sum(CUR_info.Ej(i,:) .* (CUR_info.delta .* CUR_info.Ei(:,j).'), 2);
        else
            value = 0;
        end
    end

    function [U, S, V] = svd_truncate_cur(CUR, opt)
    %SVD_TRUNCATE_CUR  Apply QR to CUR factors, then SVD and truncate.
    %   Factorization: Ej = Q1*R1, Ei' = Q2*R2
    %   Middle matrix: M = R1 * diag(delta) * R2'
    %   Perform SVD(M), then truncate by Frobenius norm threshold.
        [Q1, R1] = qr(CUR.Ej, "econ");
        [Q2, R2] = qr(CUR.Ei.', "econ");
        [U0, Sdiag, V0] = svd(R1 .* CUR.delta * R2.', "vector");

        % Determine truncation rank
        r_SVD = choose_rank_fro(Sdiag, opt.tol_rel * norm(Sdiag), opt.min_rank, opt.max_rank);

        % Return truncated SVD
        U = Q1 * U0(:, 1:r_SVD);
        S = Sdiag(1:r_SVD);
        V = Q2 * V0(:, 1:r_SVD);
    end

    function r = choose_rank_fro(s, tol, min_rank, max_rank)
    %CHOOSE_RANK_FRO  Choose truncation rank based on Frobenius tail energy.
    %   Finds smallest r such that ||s(r+1:end)||_F ≤ tol,
    %   with enforced min_rank ≤ r ≤ max_rank.
        if length(s) < min_rank
            r = length(s);
            return
        end

        % Compute tail norms
        s_sum = sqrt(cumsum(s(end:-1:1).^2));
        s_sum = s_sum(end:-1:1);

        % Smallest r where tail energy < tol
        r = find(s_sum < tol, 1, 'first');
        if isempty(r)
            r = length(s);
        elseif r == 1
            r = 1;
        else
            r = r - 1;
        end

        % Enforce bounds
        if r > max_rank
            r = max_rank;
            disp('Tolerance not satisfied, using max_rank.');
        elseif r < min_rank && min_rank <= length(s)
            r = min_rank;
        end
    end

    function sample = weighted_random_sample(low, high, w, unavailable, sample_size)
    %WEIGHTED_RANDOM_SAMPLE Weighted sampling without replacement on [low, high].
    %
    %   sample = weighted_random_sample(low, high, w, unavailable, sample_size)
    %
    %   Inputs:
    %       low         - lower bound (inclusive)
    %       high        - upper bound (inclusive)
    %       w           - weight vector, length = high - low + 1
    %       unavailable - values already selected (must be excluded)
    %       sample_size - desired number of samples
    %
    %   Output:
    %       sample      - sampled values (no duplicates, weighted)

        % Basic checks
        N = high - low + 1;
        assert(length(w) == N, 'Weight vector length mismatch.');
        w = w(:);                       % ensure column
        w = max(w, 0);                  % enforce non-negativity
    
        sample = [];
    
        % Convert unavailable values to index mask
        unavailable = unavailable(:);
        mask = true(N,1);               % true = available
        if ~isempty(unavailable)
            idx_unavail = unavailable - low + 1;
            idx_unavail = idx_unavail(idx_unavail >= 1 & idx_unavail <= N);
            mask(idx_unavail) = false;
        end
    
        % Maximum possible samples
        num_samples = min(sample_size, nnz(mask));
        if num_samples == 0
            return;
        end
    
        % Sampling loop (no replacement)
        while length(sample) < num_samples
    
            w_eff = w .* mask;          % zero out unavailable entries
            w_sum = sum(w_eff);
    
            if w_sum <= 0
                break;                  % no meaningful weights left
            end
    
            % Normalize and sample via CDF
            p = w_eff / w_sum;
            cdf = cumsum(p);
            u = rand;
            idx = find(cdf >= u, 1, 'first');
    
            % Convert index to actual value
            val = low + idx - 1;
    
            % Record and remove
            sample = [sample, val];
            mask(idx) = false;
        end
    end

end
