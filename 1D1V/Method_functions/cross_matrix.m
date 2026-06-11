function CUR = cross_matrix(fnc, Nr, Nc, opts)
%CROSS_MATRIX  Low-rank CUR decomposition using a function handle.
%
%   CUR_info = cross_matrix(fnc, Nr, Nc, opts)
%
%   Required opts fields:
%       opts.tol_cur  – stopping tolerance
%
%   Optional opts fields (defaults apply if not provided):
%       opts.max_rank_cur     – default: min(Nr, Nc)
%       opts.sample_size_cur  – default: min(10, Nr, Nc)
%       opts.weights_cur      – default: uniform weights
%
% -------------------------------------------------------------------------

    % --------------------------------------------
    % Required options
    % --------------------------------------------
    if ~isfield(opts, "tol_cur")
        error("cross_matrix:MissingRequiredField", ...
              "opts.tol_cur is required.");
    end
    tol = opts.tol_cur;

    % --------------------------------------------
    % Optional options
    % --------------------------------------------
    if ~isfield(opts, "max_rank_cur") || isempty(opts.max_rank_cur)
        max_rank = min(Nr, Nc);
    else
        max_rank = opts.max_rank_cur;
    end

    if ~isfield(opts, "sample_size_cur") || isempty(opts.sample_size_cur)
        sample_size = min([10, Nr, Nc]);
    else
        sample_size = opts.sample_size_cur;
    end

    if ~isfield(opts, "weights_cur") || isempty(opts.weights_cur)
        weights = ones(Nc,1) / Nc;
    else
        weights = opts.weights_cur(:);
        weights = weights / sum(weights);
    end

    % --------------------------------------------
    % Initialize CUR structure
    % --------------------------------------------
    CUR = struct('Ej', [], 'Ei', [], 'delta', [], 'I', [], 'J', []);
    available_I = 1:Nr;
    available_J = 1:Nc;

    % --------------------------------------------
    % Initial candidate pivot selection
    % --------------------------------------------
    nsamp = min([Nr, Nc, sample_size]);
    sample_x = randsample(available_I, nsamp);
    sample_v = randsample(available_J, nsamp, true, weights);

    sample_vals = zeros(nsamp,1);
    for k = 1:nsamp
        sample_vals(k) = abs(fnc(sample_x(k), sample_v(k)));
    end

    [~, ind] = max(sample_vals);
    i_star = sample_x(ind);

    % --------------------------------------------
    % Refine the column pivot (fix row, scan columns)
    % --------------------------------------------
    err_J = zeros(1, Nc);
    for j = available_J
        err_J(j) = fnc(i_star, j);
    end
    [~, j_star] = max(abs(err_J));

    % --------------------------------------------
    % Extract column skeleton Ej(:, j_star)
    % --------------------------------------------
    Ej = zeros(Nr,1);
    for i = 1:Nr
        Ej(i) = fnc(i, j_star);
    end
    [~, i_star] = max(abs(Ej));

    % --------------------------------------------
    % Extract row Ei(i_star, :)
    % --------------------------------------------
    Ei = zeros(1, Nc);
    for j = 1:Nc
        Ei(j) = fnc(i_star, j);
    end

    % --------------------------------------------
    % Normalize and store the CUR factors
    % --------------------------------------------
    pivot = Ej(i_star);
    delta = 1 / pivot;

    CUR.Ej    = Ej;
    CUR.Ei    = Ei;
    CUR.delta = delta;
    CUR.I     = i_star;
    CUR.J     = j_star;

    % --------------------------------------------
    % Iterative refinement
    % --------------------------------------------
    for r = 1:max_rank-1

        [Ej_new, Ei_new, delta_new, I_new, J_new, should_stop] = ...
            CUR_internal_step(CUR, [Nr, Nc], sample_size, weights, fnc, tol);

        % If internal step says stop, do so BEFORE appending empties
        if should_stop
            break;
        end

        CUR.Ej    = [CUR.Ej, Ej_new];
        CUR.Ei    = [CUR.Ei; Ei_new];
        CUR.delta = [CUR.delta, delta_new];
        CUR.I     = [CUR.I, I_new];
        CUR.J     = [CUR.J, J_new];


        if abs(delta_new) * norm(Ej_new) * norm(Ei_new) < tol
            break;
        end
    end
end

function [Ej, Ei, delta, I, J, should_stop] = CUR_internal_step( ...
    CUR_info, Mat_size, sample_size_cur, weights_cur, fnc, tol_cur)
%CUR_INTERNAL_STEP  One recursive CUR update step.
%
%   Chooses next pivot row/column based on sampled residuals.
%
% -------------------------------------------------------------------------

    should_stop = false;
    Nx = Mat_size(1);
    Nv = Mat_size(2);

    available_I = setdiff(1:Nx, CUR_info.I);
    available_J = setdiff(1:Nv, CUR_info.J);

    w = weights_cur(:);
    w(CUR_info.J) = [];
    w = w / sum(w);

    % -------------------------------
    % Sample residuals
    % -------------------------------
    nsamp = min([numel(available_I), numel(available_J), sample_size_cur]);
    sample_x = randsample(available_I, nsamp);
    sample_v = randsample(available_J, nsamp, true, w);

    sample_res = zeros(nsamp,1);
    for k = 1:nsamp
        approx_val = get_fij(CUR_info, sample_x(k), sample_v(k));
        sample_res(k) = abs(fnc(sample_x(k), sample_v(k)) - approx_val);
    end

    if all(sample_res < tol_cur)
        Ej = []; Ei = []; delta = 0; I = []; J = [];
        should_stop = true;
        return;
    end

    [~, idx] = max(sample_res);
    i_star = sample_x(idx);
    j_star = sample_v(idx);

    % -------------------------------
    % Refine column pivot
    % -------------------------------
    max_val = -inf;
    for jj = available_J
        res = fnc(i_star, jj) - get_fij(CUR_info, i_star, jj);
        if abs(res) > max_val
            max_val = abs(res);
            j_star = jj;
        end
    end

    % -------------------------------
    % Compute column
    % -------------------------------
    Ej = zeros(Nx,1);
    for ii = 1:Nx
        Ej(ii) = fnc(ii, j_star) - get_fij(CUR_info, ii, j_star);
    end

    % -------------------------------
    % Refine row pivot
    % -------------------------------
    max_val = -inf;
    for ii = available_I
        if abs(Ej(ii)) > max_val
            max_val = abs(Ej(ii));
            i_star = ii;
        end
    end

    % -------------------------------
    % Compute row
    % -------------------------------
    Ei = zeros(1, Nv);
    for jj = 1:Nv
        Ei(jj) = fnc(i_star, jj) - get_fij(CUR_info, i_star, jj);
    end

    % -------------------------------
    % Delta
    % -------------------------------
    pivot = Ej(i_star);
    if abs(pivot) < eps || isnan(pivot)
        delta = 0;
        should_stop = true;
    else
        delta = 1 / pivot;
    end

    I = i_star;
    J = j_star;
end

function f_value = get_fij(CUR_info, i, j)
% Evaluate an entry (i,j) from a CUR approximation.
%
%   f_value = get_fij(CUR_info, i, j)
%
%   Computes the (i,j)-th entry of the matrix approximated by:
%       A ≈ Ej * diag(delta) * Ei
%
%   INPUTS:
%       CUR_info - Structure containing:
%                  .Ej     - Column matrix (N×r)
%                  .Ei     - Row matrix (r×M)
%                  .delta  - Vector (r×1) of normalization coefficients
%       i        - Row index (1 ≤ i ≤ N)
%       j        - Column index (1 ≤ j ≤ M)
%
%   OUTPUT:
%       f_value  - Scalar approximation of A(i,j)
%
% -------------------------------------------------------------------------

    % Compute scalar entry
    f_value = sum((CUR_info.Ej(i,:) .* CUR_info.delta) .* CUR_info.Ei(:,j)', 2);

end
