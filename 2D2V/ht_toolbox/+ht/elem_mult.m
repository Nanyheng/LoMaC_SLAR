function [z, err, sv] = elem_mult(x, y, opts)
%ELEM_MULT Approximate elementwise multiplication of two HTD tensors.
%
%   z = ht.elem_mult(x, y, opts) returns an HTD approximation of x .* y.
%   x and y must share the same tree and mode sizes.
%
%   opts.max_rank is required. It can be a scalar or a rank vector.
%   opts.abs_eps is required. Relative tolerance is intentionally not
%   supported because the product-space spectrum does not provide a reliable
%   norm scale for x .* y.

if nargin < 3
    opts = struct();
end

validate_inputs(x, y, opts);

tree = x.tree;
D = tree.orders(1);

max_rank = expand_rank_bound(opts.max_rank, tree.N_node);
if isfield(opts, "min_rank")
    min_rank = expand_rank_bound(opts.min_rank, tree.N_node);
else
    min_rank = ones(1, tree.N_node);
end

abs_eps = inf;
if isfield(opts, "abs_eps")
    abs_eps = opts.abs_eps / sqrt(max(1, 2*D - 2));
end

x = ht.orthogonalize(x);
y = ht.orthogonalize(y);

Gx = ht.gramians_orthog(x);
Gy = ht.gramians_orthog(y);

z = x;
err = zeros(1, tree.N_node);
sv = cell(1, tree.N_node);
U_x = cell(1, tree.N_node);
U_y = cell(1, tree.N_node);

for node = 2:tree.N_node
    [Ux_full, sv_x] = left_svd_gramian(Gx{node});
    [Uy_full, sv_y] = left_svd_gramian(Gy{node});

    SV = sv_x * sv_y.';
    [sv{node}, subs] = sort(SV(:), 'descend');

    rk = choose_elem_rank(sv{node}, abs_eps, min_rank(node), max_rank(node));
    err(node) = tail_error(sv{node}, rk);

    [ind_x, ind_y] = ind2sub(size(SV), subs(1:rk));
    U_x{node} = Ux_full(:, ind_x);
    U_y{node} = Uy_full(:, ind_y);
end

for node = tree.N_node:-1:2
    if ~tree.nonleaf(node)
        Ux = x.U{node} * U_x{node};
        Uy = y.U{node} * U_y{node};
        z.U{node} = Ux .* Uy;
    else
        node_l = tree.children(node, 1);
        node_r = tree.children(node, 2);

        Bx = ht.ttm(x.B{node}, U_x{node_l}', 1);
        Bx = ht.ttm(Bx, U_x{node_r}', 2);
        Bx = ht.ttm(Bx, U_x{node}', 3);

        By = ht.ttm(y.B{node}, U_y{node_l}', 1);
        By = ht.ttm(By, U_y{node_r}', 2);
        By = ht.ttm(By, U_y{node}', 3);

        z.B{node} = Bx .* By;
    end
end

node_l = tree.children(1, 1);
node_r = tree.children(1, 2);
Bx = ht.ttm(x.B{1}, U_x{node_l}', 1);
Bx = ht.ttm(Bx, U_x{node_r}', 2);
By = ht.ttm(y.B{1}, U_y{node_l}', 1);
By = ht.ttm(By, U_y{node_r}', 2);
z.B{1} = Bx .* By;

z.rank = ht.rank(z);

end

function validate_inputs(x, y, opts)

if ~isstruct(x) || ~isstruct(y)
    error('ht:elem_mult:InvalidInput', 'x and y must be HTD structs.');
end
if ~isequal(x.tree.children, y.tree.children) || ~isequal(x.tree.dim2ind, y.tree.dim2ind)
    error('ht:elem_mult:TreeMismatch', 'x and y must have identical HT trees.');
end
if ~isequal(x.tree.modesizes, y.tree.modesizes)
    error('ht:elem_mult:SizeMismatch', 'x and y must have identical mode sizes.');
end
if ~isfield(opts, "max_rank")
    error('ht:elem_mult:MissingMaxRank', 'opts.max_rank is required.');
end
if isfield(opts, "rel_eps")
    error('ht:elem_mult:UnsupportedRelEps', ...
          ['opts.rel_eps is not supported for elem_mult because it is relative ', ...
           'to the product-space spectrum, not to the Frobenius norm of x .* y. ', ...
           'Use opts.abs_eps instead.']);
end
if ~isfield(opts, "abs_eps")
    error('ht:elem_mult:MissingAbsEps', 'opts.abs_eps is required.');
end

end

function bound = expand_rank_bound(bound, N_node)

if isscalar(bound)
    bound = bound * ones(1, N_node);
else
    bound = reshape(bound, 1, []);
end

if numel(bound) ~= N_node
    error('ht:elem_mult:RankBoundSize', 'Rank bounds must be scalar or length tree.N_node.');
end

end

function [U, s] = left_svd_gramian(G)

G = (G + G') / 2;
[U, S] = eig(G, 'vector');
[lambda, order] = sort(real(S), 'descend');
U = U(:, order);
lambda(lambda < max(lambda(1), 0) * 1e-15) = 0;
s = sqrt(max(lambda, 0));

end

function rk = choose_elem_rank(s, abs_eps, min_rank, max_rank)

n = numel(s);
max_rank = min(max_rank, n);
min_rank = min(min_rank, max_rank);

threshold = abs_eps;

tail_sq = zeros(n+1, 1);
for j = n:-1:1
    tail_sq(j) = tail_sq(j+1) + abs(s(j))^2;
end

rk = max_rank;
for k = min_rank:max_rank
    if sqrt(tail_sq(k+1)) <= threshold
        rk = k;
        break
    end
end

end

function err = tail_error(s, rk)

if rk >= numel(s)
    err = 0;
else
    err = norm(s(rk+1:end));
end

end
