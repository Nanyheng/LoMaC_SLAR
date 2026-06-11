function tree = make_tree(children, dim2ind, modesizes)
%MAKE_TREE Constructs a standardized tree structure.
%
%   tree = ht.make_tree(children, dim2ind, modesizes)
%
%   Inputs:
%       children   - [N x 2] matrix, each row is [left_child, right_child]
%       dim2ind    - [1 x D] vector, dim2ind(d) = index of node representing mode d
%       modesizes  - [1 x D] vector, size of each mode
%
%   Output:
%       tree - struct with fields:
%         .children               : [N x 2] matrix
%         .dim2ind                : [1 x D] vector
%         .modesizes              : [1 x D] vector
%         .nonleaf                : [1 x N] logical (true if node is nonleaf)
%         .tree.postorder_nonleaf : [1 x d-1] post-order traversal for nonleaf nodes
%         .node_modes             : [1 x N] cell, node_modes{i} = modes in node i
%         .orders                 : [1 x N] number of modes per node
%         .freedom                : [1 x N] product of mode sizes per node
%         .depth                  : scalar, max tree depth (edge count)
%         .N_node                 : scalar, number of nodes (including root)

    % Validate dimensions
    N = size(children, 1);
    D = length(modesizes);

    if length(dim2ind) ~= D
        error('Length of dim2ind and modesizes must match.');
    end

    if size(children, 2) ~= 2
        error('children must be an N-by-2 matrix.');
    end

    % Initialize tree
    tree.children  = children;
    tree.dim2ind   = dim2ind(:)';   % row vector
    tree.modesizes = modesizes(:)'; % row vector

    % Compute derived fields
    tree.nonleaf = (children(:,1) ~= 0) | (children(:,2) ~= 0);  % non-leaf nodes
    tree.nonleaf = tree.nonleaf(:)';

    % Number of nodes
    tree.N_node = N;

    % Computes post-order traversal for nonleaf nodes
    tree.postorder_nonleaf = ht.postorder_nonleaf(tree);

    % Initialize node_modes / orders / freedom
    tree.node_modes = cell(1, N);
    tree.orders     = zeros(1, N);
    tree.freedom    = ones(1, N);

    % Assign leaf information from dim2ind
    for d = 1:D
        node = dim2ind(d);

        if node < 1 || node > N
            error('dim2ind(%d) = %d is out of range.', d, node);
        end

        if tree.nonleaf(node)
            error('dim2ind(%d) = %d is not a leaf node.', d, node);
        end

        tree.node_modes{node} = [tree.node_modes{node}, d];
        tree.orders(node)     = tree.orders(node) + 1;
        tree.freedom(node)    = tree.freedom(node) * modesizes(d);
    end

    % Post-order traversal for node_modes / orders / freedom
    for i = tree.postorder_nonleaf
        c = children(i, :);
        left  = c(1);
        right = c(2);

        if left == 0 || right == 0
            error('Nonleaf node %d has invalid children.', i);
        end

        tree.node_modes{i} = [tree.node_modes{left}, tree.node_modes{right}];
        tree.node_modes{i} = sort(tree.node_modes{i});

        tree.orders(i)  = tree.orders(left) + tree.orders(right);
        tree.freedom(i) = tree.freedom(left) * tree.freedom(right);
    end

    % Optional consistency checks:
    % each node should correspond to a consecutive mode block
    for i = 1:N
        if isempty(tree.node_modes{i})
            error('Node %d has empty node_modes.', i);
        end

        if any(diff(tree.node_modes{i}) ~= 1)
            error('Node %d has non-consecutive node_modes = [%s].', ...
                  i, num2str(tree.node_modes{i}));
        end
    end

    % Compute depth
    tree.depth = ht.tree_depth(tree.children);

end