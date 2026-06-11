function A = full(htd, index, max_numel)
%FULL Convert an HTD tensor, or an indexed sub-tensor, to a full array.
%
%   A = ht.full(htd) expands the full tensor represented by htd.
%
%   A = ht.full(htd, index) expands only the tensor entries selected by
%   index, where index is a 1-by-D cell array of positive integer vectors.
%
%   A = ht.full(htd, index, max_numel) errors if the requested output has
%   more than max_numel entries. Use this guard when plotting large runs.

if nargin < 2 || isempty(index)
    index = default_index(htd.tree);
end
if nargin < 3 || isempty(max_numel)
    max_numel = inf;
end

tree = htd.tree;
D = tree.orders(1);
validate_index(index, tree);

out_size = cellfun(@numel, index);
if prod(out_size) > max_numel
    error('ht:full:TooManyEntries', ...
          'Requested full tensor has %g entries, exceeding max_numel = %g.', ...
          prod(out_size), max_numel);
end

U = cell(1, tree.N_node);
for d = 1:D
    node = tree.dim2ind(d);
    U{node} = htd.U{node}(index{d}, :);
end

for node = tree.postorder_nonleaf
    node_l = tree.children(node, 1);
    node_r = tree.children(node, 2);

    U_l = U{node_l};
    U_r = U{node_r};
    B = htd.B{node};
    rank_node = size(B, 3);

    U_node = zeros(size(U_l, 1) * size(U_r, 1), rank_node);
    for k = 1:rank_node
        block = U_l * B(:, :, k) * U_r.';
        U_node(:, k) = block(:);
    end

    U{node} = U_node;
    U{node_l} = [];
    U{node_r} = [];
end

A = reshape(U{1}(:, 1), out_size);

end

function index = default_index(tree)

D = tree.orders(1);
index = cell(1, D);
for d = 1:D
    index{d} = 1:tree.modesizes(d);
end

end

function validate_index(index, tree)

D = tree.orders(1);
if ~iscell(index) || numel(index) ~= D
    error('ht:full:InvalidIndex', ...
          'index must be a cell array with one entry per tensor mode.');
end

for d = 1:D
    idx = index{d};
    if ~isnumeric(idx) || isempty(idx) || any(idx(:) < 1) || ...
            any(idx(:) > tree.modesizes(d)) || any(idx(:) ~= floor(idx(:)))
        error('ht:full:InvalidIndex', ...
              'index{%d} must contain valid positive integer indices.', d);
    end
    index{d} = idx(:).';
end

end
