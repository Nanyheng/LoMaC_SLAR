function [htd, pivot_index] = HTACA_fourier(data, tree, base_rel_tol, tol_ratio, min_rank, max_rank, opts)
%HTACA_FOURIER Fourier-aware Hierarchical Tensor Adaptive Cross Approximation.
%
%   htd = ht.HTACA_fourier(data, tree, base_rel_tol, tol_ratio, min_rank, max_rank)
%   htd = ht.HTACA_fourier(..., opts)
%
%   This variant is intended for Fourier-space field solvers. It augments
%   the usual random ACA/HTACA pivot candidates with fixed low-frequency
%   diagonal anchors, which helps avoid missing dominant Fourier modes.
%
%--------------------------------------------------------------------------
% Input Function Handle Specification for HTACA
%
%   The input 'data' must be a function handle representing a d-dimensional
%   tensor with the following signature:
%
%       data = @(i1, i2, ..., id) ...
%
%   where:
%       - i1, i2, ..., id are indices corresponding to each of the d modes.
%       - The function must support two access modes:
%
%         (1) Random access mode:
%             All inputs i1, ..., id are column vectors of the same length N.
%             The function returns a column vector of length N:
%                 output = [data(i1(k), ..., id(k)) for k = 1:N]
%
%         (2) Fiber access mode:
%             One of the indices (say, iμ) is a column vector of length N,
%             while all other indices are scalars. The function should return
%             an N×1 vector:
%                 output = [data(iμ(k), ..., fixed indices) for k = 1:N]
%
%   Output:
%       - A column vector of evaluated values corresponding to the given
%         multi-index query.
%
%   Note:
%       - It is strongly recommended that users optimize the fiber access
%         mode if possible. For many physical models or data sources, fiber
%         evaluations can be made significantly faster than general random
%         access. Efficient fiber support will greatly accelerate HTACA
%         construction.
%--------------------------------------------------------------------------

    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    opts = init_fourier_opts(opts);

    % Generate subtree pool and index mappings from the original tree
    % subtree_pool: Cell array of subtrees for each node
    % par2lsub_pool, lsub2par_pool: Mappings for left subtree indices
    % par2rsub_pool, rsub2par_pool: Mappings for right subtree indices
    [subtree_pool, par2lsub_pool, lsub2par_pool, par2rsub_pool, rsub2par_pool] = ht.get_subtree_pool(tree);

    % Initialize tolerance parameters for HTACA
    % tol_ACA: ACA tolerances per node
    % tol_rounding: Rounding tolerances per node
    % first_call: Boolean flags for first call per node
    % max_norm_app: Maximum norm approximation, initialized to 1
    [tol_ACA,tol_rounding,first_call,max_norm_app] = initialize_tolerance(subtree_pool,base_rel_tol,tol_ratio);

    % Compute minimum and maximum rank bounds for pivoting
    % min_rank_HTACA, max_rank_HTACA: Rank bounds for each nonleaf node
    [min_rank_HTACA, max_rank_HTACA] = get_rank_bounds_for_pivoting(min_rank,max_rank,tree);

    % Get rounding rank limit pools
    % min_rank_pool, max_rank_pool: Cell arrays of rank limits for subtrees
    [min_rank_pool, max_rank_pool] = get_rank_limit_pool(tree);

    % Store the original tree for reference
    tree_orig = tree;

    % Initialize selected pivot index set
    pivot_index = initialize_index_set_cell(tree);

    % Initialize empty prefix index lists for recursive calling "data"
    index_lprefix = {};
    index_rprefix = {};

    % Start recursive HTACA decomposition from the root node (node 1).
    htd = recursive_htaca(data, index_lprefix, index_rprefix, {}, 1);

    % Final truncate.
    fro_norm = abs(ht.norm(htd));
    htd      = ht.truncate(htd,base_rel_tol*fro_norm,min_rank_pool{1},max_rank_pool{1});

    function htd = recursive_htaca(data, index_lprefix, index_rprefix, data_app_list, node)
    %RECURSIVE_HTACA Recursively perform HTACA
    %
    %   Inputs:
    %       data - Input tensor or function handle
    %       index_lprefix, index_rprefix - Index prefixes for left and right dimensions
    %       data_app_list - List of approximation HTDs
    %                       (the sum of the HTDs in the list is the current
    %                       approximation)
    %       node - Current tree node index
    %
    %   Output:
    %       htd:HTD for the current subtree

        % Get current subtree and its properties
        tree_now  = subtree_pool{node}; % Current subtree from the pool
        depth     = tree_now.depth; % Depth of the current subtree
        modesizes = tree_now.modesizes; % Mode sizes of the current subtree

        % Case 1: Leaf node (depth == 0)
        if depth == 0
            % Define local data access function for the current node
            data_local = @(cell_data) data(index_lprefix{:},cell_data{:},index_rprefix{:});
            % Compute basis matrix U for the leaf node
            % Evaluate data for all indices and subtract approximation
            htd.U{1} = data_local({(1:modesizes(1))'}) - ht.evaluate_fiber_sum(data_app_list,1:modesizes(1));
            htd.B{1} = []; % No core tensor for leaf nodes
            return
        % Case 2: Depth 1 (matrix-like decomposition)
        elseif depth == 1
            % Define local data access function
            data_local = @(cell_data) data(index_lprefix{:},cell_data{:},index_rprefix{:});
            % Perform Adaptive Cross Approximation (ACA) on current
            % residual "matrix"
            % Returns basis matrices U{2}, U{3}, and core tensor B{1}
            [htd.U{2}, htd.U{3}, htd.B{1}] = aca_matrix(data_local,data_app_list,tree_now.modesizes, 9, node, tree_orig.children(node,1), tree_orig.children(node,2));
            htd.tree = tree_now; % Store the current tree
            htd.rank = [1 size(htd.U{2},2) size(htd.U{3},2)]; % Set ranks for root and children
        % Case 3: Non-leaf node (depth > 1)
        else
            % Get left and right child nodes from the original tree
            node_l    = tree_orig.children(node,1);
            node_r    = tree_orig.children(node,2);

            % Initialize pivot search variables
            pivot   = inf;  % Initial pivot value (large to ensure first update)
            I = [];  % Row indices for pivot selection
            J = []; % Column indices for pivot selection
            k = 1; % Iteration counter

            % Iterate until pivot is below tolerance or minimum rank is met.
            while true
                % Use initial approximation list for first iteration, else include previous result
                if k == 1
                    ht_app_list = data_app_list;
                else
                    ht_app_list = [data_app_list ht_preR];
                end

                % Perform recursive pivot search to find the next pivot and indices
                [pivot, index_l, index_r, index , I, J] = recursive_pivot_search(0, data, index_lprefix, index_rprefix, {}, ht_app_list, I, J, node, 0);

                if abs(pivot) <= tol_ACA(node) && k >= min_rank_HTACA(node)
                    break
                end
                
                % Update maximum norm approximation for root node on first iteration
                if node == 1 && k == 1
                    max_norm_app = abs(pivot); % Set global max norm based on first pivot
                end

                % Get left subtree approximation list by contracting with right index
                ht_app_l_list   = get_left_subtensors_list(ht_app_list,index_r,node);
                lprefix_new = index_lprefix; % Keep left prefix
                rprefix_new = [index_r index_rprefix]; % Append right indices to prefix
                % Recursively decompose left subtree
                ht_l = recursive_htaca(data, lprefix_new, rprefix_new, ht_app_l_list, node_l);
                
                % Get right subtree approximation list for the selected left index
                ht_app_r_list   = get_right_subtensors_list(ht_app_list,index_l,node);
                lprefix_new = [index_lprefix index_l]; % Append left indices to prefix
                rprefix_new = index_rprefix; % Keep right prefix
                % Recursively decompose right subtree
                ht_r = recursive_htaca(data, lprefix_new, rprefix_new, ht_app_r_list, node_r);
    
                % Compute scaling factor for the core tensor
                B_root = 1./(pivot + 1e-15); % Add small epsilon to avoid division by zero

                % Assemble parent tensor for the first iteration
                if k == 1
                    ht_preR = assemble_parent_tensor_lr(B_root,ht_l, ht_r, tree_now, subtree_pool{node_l}, subtree_pool{node_r}, lsub2par_pool{node_l}, rsub2par_pool{node_r});
                % Update parent tensor for subsequent iterations
                else
                    ht_1upd = assemble_parent_tensor_lr(B_root,ht_l, ht_r, tree_now, subtree_pool{node_l}, subtree_pool{node_r}, lsub2par_pool{node_l}, rsub2par_pool{node_r});
                end

                % Adjust tolerances on first call
                if first_call(node) && k == 1
                    tol_ACA(node) = tol_ACA(node)*max_norm_app; % Scale ACA tolerance
                    fro_norm_app  = ht.norm(ht_preR); % Compute Frobenius norm of approximation
                    tol_rounding(node) = tol_rounding(node)*fro_norm_app; % Scale rounding tolerance
                    % first_call(node) = false; % Mark node as processed
                end

                % Update approximation by adding new correction term and truncating
                if k > 1
                    ht_preR = ht.add(ht_preR,ht_1upd); % Add new correction term to approximation
                    ht_preR = ht.truncate(ht_preR,tol_rounding(node),min_rank_pool{node},max_rank_pool{node}); % Truncate to control rank
                    % ht_preR = ht.truncate(ht_preR,tol_rounding(node),ones(1,2*tree_now.orders(1)-1),max_rank_pool{node}); % Truncate to control rank
                end

                 % Stop if maximum pivoting rank is reached
                if k >= max_rank_HTACA(node)
                    break
                end
                k = k + 1; % Increment iteration counter
            end

            % Record pivot index
            if first_call(node)
                pivot_index{node_l}{1} = I;
                pivot_index{node_r}{1} = J;
                first_call(node) = false;
            else
                pivot_index{node_l} = [pivot_index{node_l} I];
                pivot_index{node_r} = [pivot_index{node_r} J];
            end

            htd = ht_preR;
        end
    end

    function [U1, U2, B] = aca_matrix(data_local, data_app_list, Adim, sample_size, node, node_l, node_r)
    %ACA_MATRIX: Perform ACA on a residual matrix at depth 1
    %
    %   Inputs:
    %       data_local - Function handle to access matrix data
    %       data_app_list - List of approximation tensors
    %                       (the sum of the HTDs in the list is the current
    %                       approximation)
    %       Adim - Matrix dimensions [rows, cols]
    %       sample_size - Number of samples for pivot search
    %       node - Current tree node index
    %       node_l - Left child of node
    %       node_r - Right child of node

    % Outputs:
    %   U1, U2 - Basis matrices for rows and columns
    %   B - Core tensor (diagonal matrix of scaling factors)

        % Initialize CUR decomposition information
        CUR_info.Ej    = []; % Column fibers
        CUR_info.delta = []; % Scaling factors
        CUR_info.Ei    = []; % Row fibers
        I     = []; % Selected row indices
        J     = []; % Selected column indices
        
        % Iterate until pivot is below tolerance or minimum rank is met
        k = 1;
        pivot = inf;
        while true
            % Fourier-aware candidate pairs: fixed low-frequency diagonal
            % anchors plus the usual random samples.
            [I_sample, J_sample] = sample_matrix_candidate_pairs(Adim, I, J, sample_size);
        
            % Compute errors for sampled indices
            indices = [{I_sample'} {J_sample'}];
            sample_errs = abs( data_local(indices) - ht.evaluate_index_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:}) );
            
            % Find maximum error and corresponding indices
            [~,ind] = max(sample_errs);
            i_star = I_sample(ind);
            j_star = J_sample(ind);
        
            % Pre-step: probe row and column directions independently from (i_star, j_star)
            indices = [{i_star} {(1:Adim(2))'}];
            err_row = data_local(indices) - ht.evaluate_fiber_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:});
            [p_row, j_row] = max(abs(err_row));

            indices = [{(1:Adim(1))'} {j_star}];
            err_col = data_local(indices) - ht.evaluate_fiber_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:});
            [p_col, i_col] = max(abs(err_col));

            if p_col >= p_row
                % Col search won: update i_star, follow-up row search gives Ei_ and j_star
                i_star = i_col;
                indices = [{i_star} {(1:Adim(2))'}];
                Ei_ = ( data_local(indices) - ht.evaluate_fiber_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:}) ).';
                [~, j_star] = max(abs(Ei_));
                % Column fiber at final j_star
                indices = [{(1:Adim(1))'} {j_star}];
                Ej_ = data_local(indices) - ht.evaluate_fiber_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:});
            else
                % Row search won: update j_star, follow-up col search gives Ej_ and i_star
                j_star = j_row;
                indices = [{(1:Adim(1))'} {j_star}];
                Ej_ = data_local(indices) - ht.evaluate_fiber_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:});
                [~, i_star] = max(abs(Ej_));
                % Row fiber at final i_star
                indices = [{i_star} {(1:Adim(2))'}];
                Ei_ = ( data_local(indices) - ht.evaluate_fiber_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:}) ).';
            end

            % Compute pivot value at (i_star, j_star)
            indices = [{i_star} {j_star}];
            pivot = data_local(indices) - ht.evaluate_index_sum(data_app_list,indices{:}) - get_cur_value(CUR_info,indices{:}) + 1e-15;
            
            % Update CUR decomposition
            CUR_info.delta = [CUR_info.delta,1/pivot];
            CUR_info.Ej    = [CUR_info.Ej, Ej_];
            CUR_info.Ei    = [CUR_info.Ei; Ei_];
            I     = [I, i_star];
            J     = [J, j_star];

            % Adjust tolerance on first call
            if first_call(node) && k == 1
                if node == 1
                    max_norm_app = abs(pivot);
                end
                tol_ACA(node) = tol_ACA(node)*max_norm_app;
                % first_call(node) = false;
            end

            if sample_errs(ind) <= tol_ACA(node) && k >= min_rank_HTACA(node)
                pivot = sample_errs(ind);
                break
            end
        
            % Stop if maximum rank is reached
            if k >= max_rank_HTACA(node)
                break
            end
            k = k + 1;
        end
        
        % Assign output matrices
        U1     = CUR_info.Ej;  % Column basis matrix
        U2     = CUR_info.Ei.';% Row basis matrix
        B     = diag(CUR_info.delta); % Diagonal core tensor

        % Record pivot index
        if first_call(node)
            pivot_index{node_l}{1} = I;
            pivot_index{node_r}{1} = J;
            first_call(node) = false;
        else
            pivot_index{node_l} = [pivot_index{node_l} I];
            pivot_index{node_r} = [pivot_index{node_r} J];
        end

    end

    function value = get_cur_value(CUR_info,i,j)
    %GET_CUR_VALUE: Compute CUR decomposition value at specific indices
    %   Inputs:
    %       CUR_info - Structure containing Ej (column fibers), Ei (row fibers), delta (scaling factors)
    %       i, j - Row and column indices
    %   Output:
    %       value - Reconstructed value at (i, j) using CUR decomposition
        if ~isempty(CUR_info.delta)
            % Compute value as sum of scaled outer products
            value = sum(CUR_info.Ej(i,:).*(CUR_info.delta.*CUR_info.Ei(:,j).'),2);
        else
            value = 0; % Return 0 if no decomposition exists
        end
    
    end

    function [pivot, index_l, index_r , index, I, J] = recursive_pivot_search(pivot, data, index_lprefix, index_rprefix, index, ht_app_list, I, J, node, level)
    %RECURSIVE_PIVOT_SEARCH: Recursively search for pivot in hierarchical structure
    %   Inputs:
    %       pivot - Current pivot value
    %       data - Input tensor or function handle
    %       index_lprefix, index_rprefix - Index prefixes for left and right dimensions
    %       index - Current index set
    %       ht_app_list - List of approximation tensors
    %                     (the sum of the HTDs in the list is the current
    %                       approximation)
    %       I, J - Selected indices for current node
    %       node - Current tree node index
    %       level - Recursion level
    %   Outputs:
    %       pivot - Updated pivot value
    %       index_l, index_r - Left and right indices for pivot
    %       index - Combined index set
    %       I, J - Updated selected indices

        % Define local data access function using prefixes
        data_local = @(cell_data) data(index_lprefix{:},cell_data{:},index_rprefix{:});

        % Get current subtree and its properties
        tree_now   = subtree_pool{node}; % Current subtree
        depth      = tree_now.depth; % Depth of current subtree
        modesizes  = tree_now.modesizes; % Mode sizes of current subtree

        % Case 1: Leaf node (depth == 0)
        if depth == 0
            % Evaluate residual: data minus approximation for all indices
            vals              = data_local({(1:modesizes(1))'}) - ht.evaluate_fiber_sum(ht_app_list,1:modesizes(1));
            [abs_p_candi,ind] = max(abs(vals)); % Find maximum absolute residual and its index
    
            % Update pivot and index if candidate is larger
            if abs(pivot) < abs_p_candi
                index   = {ind}; % Set index to the position of maximum residual
                pivot   = vals(ind); % Update pivot value
            end

            index_l = {}; % No left indices for leaf node
            index_r = {}; % No right indices for leaf node
            I = []; % No row indices for leaf node
            J = []; % No column indices for leaf node
            return
        % Case 2: Non-leaf node (depth > 0)
        else
            % Get child nodes and dimension information
            ch_now    = tree_now.children(1,:); % Children of current node
            modesizes = tree_now.modesizes; % Mode sizes for current tree
            D         = tree_now.orders(1); % Order (number of dimensions) of current tree
            ord_l     = tree_now.orders(ch_now(1)); % Order of left child
            ord_r     = tree_now.orders(ch_now(2)); % Order of right child
            j_l       = cell(1,ord_l); % Initialize left index cell array
            j_r       = cell(1,ord_r); % Initialize right index cell array
        
            % Determine number of iterations and sample size
            max_iter    = D - 1; % Number of refinement sweeps after the initial seed
            sample_size = ht.determine_sample_size(D); % Sample size for random sampling

            % Sample child multi-indices directly so diagonal Fourier
            % anchors can be inserted before the usual random candidates.
            [j_l, j_r, samp_i, samp_j] = sample_node_candidate_multi_indices( ...
                modesizes, ord_l, ord_r, I, J, sample_size);
            
            % Compute residual values for sampled indices
            vals    = data_local([j_l j_r]) - ht.evaluate_index_sum(ht_app_list,j_l{:},j_r{:});
            [abs_p_candi,ind]   = max(abs(vals)); % Find maximum absolute residual and its index
    
            % Update pivot and indices if candidate is larger
            if abs(pivot) < abs_p_candi
                index_l = cellfun(@(x) x(ind), j_l, 'UniformOutput', false); % Extract left indices
                index_r = cellfun(@(x) x(ind), j_r, 'UniformOutput', false); % Extract right indices
                pivot   = vals(ind); % Update pivot value
            else
                index_l = index(1:ord_l); % Keep previous left indices
                index_r = index(ord_l+1:end); % Keep previous right indices
            end

            % Pre-step: probe both subtrees independently from initial (index_l, index_r)
            node_l = tree_orig.children(node,1);
            node_r = tree_orig.children(node,2);

            ht_app_l_list = get_left_subtensors_list(ht_app_list,index_r,node);
            [pivot_col, ~, ~, index_l_col] = recursive_pivot_search(0, data, index_lprefix, [index_r index_rprefix], index_l, ht_app_l_list, [], [], node_l, level+1);

            ht_app_r_list = get_right_subtensors_list(ht_app_list,index_l,node);
            [pivot_row, ~, ~, index_r_row] = recursive_pivot_search(0, data, [index_lprefix index_l], index_rprefix, index_r, ht_app_r_list, [], [], node_r, level+1);

            if abs(pivot_col) >= abs(pivot_row)
                % Col search won: update index_l, follow-up row search with updated index_l
                index_l = index_l_col;
                pivot   = pivot_col;
                loop_col_first = false; % next rounds: row-first then col
                ht_app_r_list = get_right_subtensors_list(ht_app_list,index_l,node);
                [pivot_fu, ~, ~, index_r] = recursive_pivot_search(0, data, [index_lprefix index_l], index_rprefix, index_r, ht_app_r_list, [], [], node_r, level+1);
                if abs(pivot_fu) > abs(pivot), pivot = pivot_fu; end
            else
                % Row search won: update index_r, follow-up col search with updated index_r
                index_r = index_r_row;
                pivot   = pivot_row;
                loop_col_first = true; % next rounds: col-first then row
                ht_app_l_list = get_left_subtensors_list(ht_app_list,index_r,node);
                [pivot_fu, ~, ~, index_l] = recursive_pivot_search(0, data, index_lprefix, [index_r index_rprefix], index_l, ht_app_l_list, [], [], node_l, level+1);
                if abs(pivot_fu) > abs(pivot), pivot = pivot_fu; end
            end
            index = [index_l index_r];

            % Refinement loop: alternate from round 2 onwards in the determined direction
            for k = 2:max_iter
                if loop_col_first
                    % Col (left) first, then row (right)
                    ht_app_l_list = get_left_subtensors_list(ht_app_list,index_r,node);
                    [pivot, ~, ~, index_l] = recursive_pivot_search(pivot, data, index_lprefix, [index_r index_rprefix], index_l, ht_app_l_list, [], [], node_l, level+1);
                    ht_app_r_list = get_right_subtensors_list(ht_app_list,index_l,node);
                    [pivot, ~, ~, index_r] = recursive_pivot_search(pivot, data, [index_lprefix index_l], index_rprefix, index_r, ht_app_r_list, [], [], node_r, level+1);
                else
                    % Row (right) first, then col (left)
                    ht_app_r_list = get_right_subtensors_list(ht_app_list,index_l,node);
                    [pivot, ~, ~, index_r] = recursive_pivot_search(pivot, data, [index_lprefix index_l], index_rprefix, index_r, ht_app_r_list, [], [], node_r, level+1);
                    ht_app_l_list = get_left_subtensors_list(ht_app_list,index_r,node);
                    [pivot, ~, ~, index_l] = recursive_pivot_search(pivot, data, index_lprefix, [index_r index_rprefix], index_l, ht_app_l_list, [], [], node_l, level+1);
                end
                index = [index_l index_r];
            end

            % Update selected indices at top level
            if level == 0
                % Convert left indices to linear index if multi-dimensional
                if ord_l > 1
                    i_ = sub2ind(modesizes(1:ord_l),index_l{:});
                else
                    i_ = index_l{1};
                end
                % Convert right indices to linear index if multi-dimensional
                if ord_r > 1
                    j_ = sub2ind(modesizes(ord_l+1:end),index_r{:});
                else
                    j_ = index_r{1};
                end
                I = [I i_]; % Append to row indices
                J = [J j_]; % Append to column indices
            else
                I = []; J = []; % No indices updated at deeper levels
            end
        end
    end

    function ht_l_list = get_left_subtensors_list(ht_list,index_r,node)
    %GET_LEFT_SUBTENSORS_LIST: Extract left subtensors for a given right index
    %   Inputs:
    %       ht_list - List of hierarchical tensors (each containing U, B, rank, tree)
    %       index_r - Right index set for contraction
    %       node - Current tree node index
    %   Output:
    %       ht_l_list - List of left subtensors corresponding to the left subtree

        % Check if input tensor list is non-empty
        if ~isempty(ht_list)
            % Get current tree and left subtree information
            tree_now    = subtree_pool{node}; % Current subtree
            node_l      = tree_orig.children(node,1); % Left child node index
            tree_l      = subtree_pool{node_l}; % Left subtree
            par2lsub    = par2lsub_pool{node}; % Parent-to-left-subtree index mapping
            N_list      = length(ht_list); % Number of tensors in the input list
            D           = tree_now.orders(1); % Order (number of dimensions) of current tree
            D_l         = tree_l.orders(1); % Order of left subtree
            N_l         = tree_l.N_node; % Number of nodes in left subtree
            N_nonleaf_r = D - D_l - 1; % Number of non-leaf nodes in right subtree
        
            % Initialize output list for left subtensors
            ht_l_list = cell(1,N_list);

            % Process each tensor in the input list
            for k = 1: N_list
                % Initialize subtensor structure with basis matrices (U), core tensors (B), and ranks
                ht_l_list{k}.U = cell(1,N_l);
                ht_l_list{k}.B = cell(1,N_l);
                U_temp = ht_list{k}.U; % Temporary copy of basis matrices
                B_temp = ht_list{k}.B; % Temporary copy of core tensors
                rank_  = ht_list{k}.rank; % Temporary copy of ranks

                % Copy basis matrices for dimensions associated with left subtree
                for d = 1: D_l
                    node_l     = tree_l.dim2ind(d);  % Map dimension to left subtree node
                    node_l_par = tree_now.dim2ind(d); % Map dimension to parent node
                    ht_l_list{k}.U{node_l} = U_temp{node_l_par}; % Copy basis matrix
                    ht_l_list{k}.rank(node_l) = rank_(node_l_par); % Copy corresponding rank
                end
        
                % Contract basis matrices for right subtree dimensions using index_r
                for d = D_l+1 : D
                    % Select row of basis matrix corresponding to index_r for right dimensions
                    U_temp{tree_now.dim2ind(d)} = U_temp{tree_now.dim2ind(d)}(index_r{d-D_l},:);
                end
        
                % Copy core tensors for higher non-leaf nodes (associated with left subtree)
                for i = tree_now.postorder_nonleaf(N_nonleaf_r+1:end-1)
                    ht_l_list{k}.B{par2lsub(i)} = ht_list{k}.B{i};
                    ht_l_list{k}.rank(par2lsub(i)) = rank_(i);
                end
        
                % Contract core tensors for lower non-leaf nodes (associated with right subtree)
                for i = tree_now.postorder_nonleaf(1: N_nonleaf_r)
                    l  = tree_now.children(i,1); % Left child of current node
                    r  = tree_now.children(i,2); % Right child of current node
                    B  = B_temp{i}; % Core tensor
                    Ul = U_temp{l}; % Left basis matrix
                    Ur = U_temp{r}; % Right basis matrix
        
                    r_l = rank_(l); % Rank of left child
                    r_r = rank_(r); % Rank of right child
                    r_i = rank_(i); % Rank of current node
        
                    % Perform tensor contraction
                    AB          = pagemtimes(Ul,reshape(B,r_l,[])); % Matrix multiplication: Ul * B
                    CC          = repmat(Ur, 1, r_i); % Replicate right basis matrix
                    V_          = reshape(AB.*CC,1,r_r,r_i); % Element-wise multiplication and reshape
                    U_temp{i}   = reshape(sum(V_,2),1,r_i); % Sum along second dimension
                end

                % Handle leaf case for left subtree
                if tree_l.depth == 0
                    r = tree_now.children(1,2); % Right child
                    B = B_temp{1}*U_temp{r}.'; % Contract root core tensor with right basis
                    l = tree_now.children(1,1); % Left child
                    ht_l_list{k}.U{1} = U_temp{l}*B; % Compute basis matrix for leaf
                    ht_l_list{k}.B{1} = []; % No core tensor for leaf node
                    continue
                end
        
                % Handle non-leaf case
                r = tree_now.children(1,2); % Right child
                B = ht_list{k}.B{1}*U_temp{r}.'; % Contract root core tensor with right basis
                l = tree_now.children(1,1); % Left child
                if size(B,1)  > 1
                    % Tensor-matrix multiplication for multi-dimensional core tensor
                    ht_l_list{k}.B{1} = ht.ttm(ht_list{k}.B{l},B.',3);
                else
                    % Matrix multiplication for single-dimensional core tensor
                    ht_l_list{k}.B{1} = ht_list{k}.B{l}*B;
                end
                ht_l_list{k}.tree = tree_l; % Assign left subtree
                ht_l_list{k}.rank(1) = 1; % Set root rank to 1
            end
        else
            ht_l_list = {}; % Return empty list if input is empty
        end
    
    end

    function ht_r_list = get_right_subtensors_list(ht_list,index_l,node)
    %GET_RIGHT_SUBTENSORS_LIST: Extract right subtensors for a given left index
    %   Inputs:
    %       ht_list - List of hierarchical tensors (each containing U, B, rank, tree)
    %       index_l - Left index set for contraction
    %       node - Current tree node index
    %   Output:
    %       ht_r_list - List of right subtensors corresponding to the right subtree

        % Check if input tensor list is non-empty
        if ~isempty(ht_list)
            % Get current tree and right subtree information
            tree_now    = subtree_pool{node}; % Current subtree
            node_r      = tree_orig.children(node,2); % Right child node index
            tree_r      = subtree_pool{node_r}; % Right subtree
            par2rsub    = par2rsub_pool{node}; % Parent-to-right-subtree index mapping
            N_list      = length(ht_list); % Number of tensors in the input list
            D           = tree_now.orders(1); % Order of current tree
            D_r         = tree_r.orders(1); % Order of right subtree
            D_l         = D - D_r; % Order of left subtree
            N_r         = tree_r.N_node; % Number of nodes in right subtree
            N_nonleaf_r = D_r - 1; % Number of non-leaf nodes in right subtree
        
            % Initialize output list for right subtensors
            ht_r_list = cell(1,N_list);

            % Process each tensor in the input list
            for k = 1: N_list
                % Initialize subtensor structure
                ht_r_list{k}.U = cell(1,N_r);
                ht_r_list{k}.B = cell(1,N_r);
                U_temp = ht_list{k}.U; % Temporary copy of basis matrices
                B_temp = ht_list{k}.B; % Temporary copy of core tensors
                rank_  = ht_list{k}.rank; % Temporary copy of ranks

                % Copy basis matrices for dimensions associated with right subtree
                for d = 1: D_r
                    node_r     = tree_r.dim2ind(d); % Map dimension to right subtree node
                    node_r_par = tree_now.dim2ind(D_l+d); % Map dimension to parent node
                    ht_r_list{k}.U{node_r} = U_temp{node_r_par}; % Copy basis matrix
                    ht_r_list{k}.rank(node_r) = rank_(node_r_par); % Copy corresponding rank
                end
        
                % Contract basis matrices for left subtree dimensions using index_l
                for d = 1 : D_l
                    % Select row of basis matrix corresponding to index_l for left dimensions
                    U_temp{tree_now.dim2ind(d)} = U_temp{tree_now.dim2ind(d)}(index_l{d},:);
                end
        
                % Copy core tensors for lower non-leaf nodes (associated with right subtree)
                for i = tree_now.postorder_nonleaf(1: N_nonleaf_r)
                    ht_r_list{k}.B{par2rsub(i)} = ht_list{k}.B{i};
                    ht_r_list{k}.rank(par2rsub(i)) = ht_list{k}.rank(i);
                end
        
                % Contract core tensors for higher non-leaf nodes
                for i = tree_now.postorder_nonleaf(N_nonleaf_r+1:end-1)
                    l  = tree_now.children(i,1); % Left child
                    r  = tree_now.children(i,2); % Right child
                    B  = B_temp{i}; % Core tensor
                    Ul = U_temp{l}; % Left basis matrix
                    Ur = U_temp{r}; % Right basis matrix
        
                    r_l = rank_(l); % Rank of left child
                    r_r = rank_(r); % Rank of right child
                    r_i = rank_(i); % Rank of current node
        
                    % Perform tensor contraction
                    AB          = pagemtimes(Ul,reshape(B,r_l,[])); % Matrix multiplication: Ul * B
                    CC          = repmat(Ur, 1, r_i); % Replicate right basis matrix
                    V_          = reshape(AB.*CC,1,r_r,r_i); % Element-wise multiplication and reshape
                    U_temp{i}   = reshape(sum(V_,2),1,r_i); % Sum along second dimension
                end

                % Handle leaf case for right subtree
                if tree_r.depth == 0
                    l = tree_now.children(1,1); % Left child
                    B = U_temp{l}*B_temp{1}; % Contract root core tensor with left basis
                    r = tree_now.children(1,2); % Right child
                    ht_r_list{k}.U{1} = U_temp{r}*B.'; % Compute basis matrix for leaf
                    ht_r_list{k}.B{1} = []; % No core tensor for leaf node
                    continue
                end
        
                % Handle non-leaf case
                l = tree_now.children(1,1); % Left child
                B = U_temp{l}*ht_list{k}.B{1}; % Contract root core tensor with left basis
                r = tree_now.children(1,2); % Right child
                if size(B,2) > 1
                    % Tensor-matrix multiplication for multi-dimensional core tensor
                    ht_r_list{k}.B{1} = ht.ttm(ht_list{k}.B{r},B,3);
                else
                    % Matrix multiplication for single-dimensional core tensor
                    ht_r_list{k}.B{1} = ht_list{k}.B{r}*B;
                end
                ht_r_list{k}.tree = tree_r; % Assign right subtree
                ht_r_list{k}.rank(1) = 1; % Set root rank to 1
            end
        else
            ht_r_list = {}; % Return empty list if input is empty
        end
    end

    function htd = assemble_parent_tensor_lr(B_root,ht_l, ht_r, tree_par, tree_l, tree_r, lsub2par, rsub2par)
    %ASSEMBLE_PARENT_TENSOR_LR: Assemble parent tensor from left and right subtensors
    %   Inputs:
    %       B_root - Scaling factor for the root core tensor
    %       ht_l - Left subtensor structure (containing U, B, rank, tree)
    %       ht_r - Right subtensor structure
    %       tree_par - Parent tree structure
    %       tree_l - Left subtree structure
    %       tree_r - Right subtree structure
    %       lsub2par - Left subtree-to-parent index mapping
    %       rsub2par - Right subtree-to-parent index mapping
    %   Output:
    %       htd: Assembled hierarchical tensor for the parent node

        % Initialize hierarchical tensor structure with zeros
        htd = ht.zeros(tree_par);
        htd.B{1} = B_root; % Set root core tensor to scaling factor
        htd.rank = ones(1,tree_par.N_node); % Initialize ranks to 1 for all nodes
        
        % Copy basis matrices and ranks from left subtree
        for d = 1: tree_l.orders(1)
            node = tree_l.dim2ind(d); % Map dimension to left subtree node
            htd.U{lsub2par(node)} = ht_l.U{node}; % Copy basis matrix
            htd.rank(lsub2par(node)) = size(ht_l.U{node},2); % Set rank based on basis matrix size
        end
    
        % Copy core tensors and ranks from left subtree for non-leaf nodes
        for i = tree_l.postorder_nonleaf
            htd.B{lsub2par(i)} = ht_l.B{i}; % Copy core tensor
            htd.rank(lsub2par(i)) = size(ht_l.B{i},3); % Set rank based on core tensor size
        end
    
        % Copy basis matrices and ranks from right subtree
        for d = 1: tree_r.orders(1)
            node = tree_r.dim2ind(d); % Map dimension to right subtree node
            htd.U{rsub2par(node)} = ht_r.U{node}; % Copy basis matrix
            htd.rank(rsub2par(node)) = size(ht_r.U{node},2); % Set rank based on basis matrix size
        end
    
        % Copy core tensors and ranks from right subtree for non-leaf nodes
        for i = tree_r.postorder_nonleaf
            htd.B{rsub2par(i)} = ht_r.B{i}; % Copy core tensor
            htd.rank(rsub2par(i)) = size(ht_r.B{i},3); % Set rank based on core tensor size
        end
    
        htd.tree = tree_par; % Assign parent tree to the output structure
    end

    function [I_sample, J_sample] = sample_matrix_candidate_pairs(Adim, I, J, sample_size)
        anchors = diagonal_anchor_indices(min(Adim));
        I_random = random_sample(1, Adim(1), I, sample_size);
        J_random = random_sample(1, Adim(2), J, sample_size);
        sample_count = min(numel(I_random), numel(J_random));
        I_sample = [anchors(:).', I_random(1:sample_count)];
        J_sample = [anchors(:).', J_random(1:sample_count)];
    end

    function [j_l, j_r, samp_i, samp_j] = sample_node_candidate_multi_indices(modesizes, ord_l, ord_r, I, J, sample_size)
        % Anchor part: always fixed, never filtered
        [j_l_a, j_r_a, samp_i_a, samp_j_a] = anchored_node_multi_samples(modesizes, ord_l, ord_r);

        % Random part: sample linearized indices avoiding already-selected (I, J)
        m_size = [prod(modesizes(1:ord_l)) prod(modesizes(ord_l+1:end))];
        samp_i_r = random_sample(1, m_size(1), I, sample_size);
        samp_j_r = random_sample(1, m_size(2), J, sample_size);
        sample_count = min(length(samp_i_r), length(samp_j_r));
        samp_i_r = samp_i_r(1:sample_count);
        samp_j_r = samp_j_r(1:sample_count);
        j_l_r = cell(1, ord_l);
        j_r_r = cell(1, ord_r);
        [j_l_r{:}] = ind2sub_(modesizes(1:ord_l), samp_i_r');
        [j_r_r{:}] = ind2sub_(modesizes(ord_l+1:end), samp_j_r');

        % Combine: anchors always first, then random
        j_l   = cellfun(@(a,b) [a; b], j_l_a, j_l_r, 'UniformOutput', false);
        j_r   = cellfun(@(a,b) [a; b], j_r_a, j_r_r, 'UniformOutput', false);
        samp_i = [samp_i_a(:).', samp_i_r];
        samp_j = [samp_j_a(:).', samp_j_r];
    end

    function idx = diagonal_anchor_indices(n)
        k = min(opts.low_freq_K, n);
        idx = unique([2:min(k+1, n), max(1, n-k+1):n], 'stable');
        idx = idx(idx >= 1 & idx <= n);
    end

    function [j_l, j_r, samp_i, samp_j] = anchored_node_multi_samples(modesizes, ord_l, ord_r)
        % Return diagonal anchor multi-indices only; no random part, no filtering.
        D_node = numel(modesizes);
        anchors = diagonal_anchor_indices(min(modesizes));
        full_idx = cell(1, D_node);
        for d = 1:D_node
            full_idx{d} = anchors(:);
        end
        j_l    = full_idx(1:ord_l);
        j_r    = full_idx(ord_l+1:end);
        samp_i = local_sub2ind(modesizes(1:ord_l),    j_l{:});
        samp_j = local_sub2ind(modesizes(ord_l+1:end), j_r{:});
    end

    function lin = local_sub2ind(sz, varargin)
        if numel(sz) == 1
            lin = varargin{1};
        else
            lin = sub2ind(sz, varargin{:});
        end
    end

    function [min_rank_pool, max_rank_pool] = get_rank_limit_pool(tree)
    %GET_RANK_LIMIT_POOL: Generate rank limit pools for subtrees
    %   Input:
    %       tree - Original tree structure
    %   Outputs:
    %       min_rank_pool - Cell array of minimum rank limits for each subtree
    %       max_rank_pool - Cell array of maximum rank limits for each subtree

        % Initialize cell arrays for minimum and maximum rank limits
        min_rank_pool = cell(1,tree.N_node);
        max_rank_pool = cell(1,tree.N_node);

        % Set rank limits for the root node
        min_rank_pool{1} = min_rank;
        max_rank_pool{1} = max_rank;

        % Get left and right child nodes of the root
        l = tree.children(1,1);
        r = tree.children(1,2);

        % Recursively propagate rank limits to subtrees
        dfs(l,lsub2par_pool{l},1);
        dfs(r,rsub2par_pool{r},1);

        function dfs(node,sub2par,par_node)
            % Get child nodes
            node_l = tree.children(node,1); % Left child
            node_r = tree.children(node,2); % Right child

            % Get current subtree
            tree_now = subtree_pool{node};

            % Initialize rank limit arrays for current subtree
            min_rank_pool{node} = zeros(1,subtree_pool{node}.N_node);
            max_rank_pool{node} = zeros(1,subtree_pool{node}.N_node);

            % Propagate rank limits for dimensions
            for d = 1: tree_now.orders(1)
                node_d = tree_now.dim2ind(d);  % Map dimension to node
                min_rank_pool{node}(node_d) = min_rank_pool{par_node}(sub2par(node_d)); % Copy minimum rank
                max_rank_pool{node}(node_d) = max_rank_pool{par_node}(sub2par(node_d)); % Copy maximum rank
            end

            % Propagate rank limits for non-leaf nodes (excluding root)
            for i = tree_now.postorder_nonleaf(1:end-1)
                min_rank_pool{node}(i) = min_rank_pool{par_node}(sub2par(i)); % Copy minimum rank from parent
                max_rank_pool{node}(i) = max_rank_pool{par_node}(sub2par(i)); % Copy maximum rank from parent
            end

            % Set rank limits for the root of the subtree to 1
            min_rank_pool{node}(1) = 1; % Root minimum rank
            max_rank_pool{node}(1) = 1; % Root maximum rank

            % Recursively process left child if it exists
            if node_l > 0
                dfs(node_l,lsub2par_pool{node_l},node);
            end
            % Recursively process right child if it exists
            if node_l > 0
                dfs(node_r,rsub2par_pool{node_r},node);
            end

        end
    end

end

function [tol_ACA,tol_rounding,first_call,max_norm_app] = initialize_tolerance(subtree_pool,base_rel_tol,tol_ratio)
%INITIALIZE_TORLERANCE Initialize tolerance parameters for HTACA
%
%   Inputs:
%       subtree_pool - cell array containing subtree information, each element is a tree node
%       base_rel_tol - base relative tolerance for the ACA algorithm
%       tol_ratio    - tolerance scaling ratio, used to adjust tolerance based on tree depth
%
%   Outputs:
%       tol_ACA      - array of ACA tolerances, one for each tree node
%       tol_rounding - array of rounding tolerances, one for each tree node
%       first_call   - boolean array indicating if each node is called for the first time
%       max_norm_app - maximum norm approximation value, initialized to 1

    % Extract information from the first subtree (original tree)
    tree_orig  = subtree_pool{1};          % Get the first tree from the subtree pool
    depth_orig = tree_orig.depth;          % Get the depth of the original tree
    children   = tree_orig.children;       % Get the children information
    nonleaf    = tree_orig.nonleaf;        % Get the non-leaf node indicator array
    tol_ACA      = zeros(1, tree_orig.N_node); % Initialize ACA tolerance array with zeros, length equals number of nodes
    tol_rounding = zeros(1, tree_orig.N_node); % Initialize rounding tolerance array with zeros, length equals number of nodes
    first_call   = true(1, tree_orig.N_node);  % Initialize first-call array with true, indicating all nodes are first-called

    % Set initial values
    tol_ACA(1)      = base_rel_tol;        % Set the ACA tolerance for the root node to the base relative tolerance
    tol_rounding(:) = 1e-14;                         % Set all rounding tolerances to 1e-14 (a small value for numerical rounding)
    max_norm_app    = 1;                             % Initialize maximum norm approximation to 1

    % Call depth-first search (DFS) starting from the root node (node 1)
    dfs(1)

    % Nested function: Depth-first search (DFS) to recursively set ACA tolerances for child nodes
    % Input:
    %   node: Index of the current node being processed
    function dfs(node)
        ch = children(node,:); % Get the children of the current node

        % Process the first child (if it is a non-leaf node)
        if nonleaf(ch(1)) % Check if the first child is a non-leaf node
            depth  = subtree_pool{ch(1)}.depth; % Get the depth of the first child node
            ratio_ = (tol_ratio)^(depth_orig - depth); % Compute tolerance scaling ratio based on depth difference
            tol_ACA(ch(1)) = ratio_*tol_ACA(1); % Set ACA tolerance for the first child, scaled from root tolerance
            dfs(ch(1)); % Recursively call DFS on the first child
        end

        % Process the second child (if it is a non-leaf node)
        if nonleaf(ch(2))
            depth  = subtree_pool{ch(2)}.depth;
            ratio_ = (tol_ratio)^(depth_orig - depth);
            tol_ACA(ch(2)) = ratio_*tol_ACA(1);
            dfs(ch(2)) 
        end
    end
end

function [min_rank_HTACA, max_rank_HTACA] = get_rank_bounds_for_pivoting(min_rank,max_rank,tree)
%GET_RANK_BOUNDS_FOR_PIVOTING Compute minimum and maximum rank bounds for pivoting in HTACA
%
%   Inputs:
%       min_rank - array of minimum rounding ranks for each tree node
%       max_rank - Array of maximum rounding ranks for each tree node
%       tree - tree structure containing node information
%
%   Outputs:
%       min_rank_HTACA: array of minimum rank bounds for HTACA pivoting, one for each nonleaf node
%       max_rank_HTACA: array of maximum rank bounds for HTACA pivoting, one for each nonleaf node

    % Initialize arrays for minimum and maximum rank bounds
    min_rank_HTACA = zeros(1,tree.N_node); % Initialize min rank bounds with zeros, length equals number of nodes
    max_rank_HTACA = zeros(1,tree.N_node); % Initialize max rank bounds with zeros, length equals number of nodes

    % Iterate over non-leaf nodes in postorder traversal
    for i = tree.postorder_nonleaf
        ch = tree.children(i,:); % Get the children of the current node

        % Compute initial minimum rank bound for the current node
        % Set to twice the maximum of the children's minimum rounding ranks
        min_rank_HTACA(i) = 2*max(min_rank(ch(1)),min_rank(ch(2)));
        % Compute initial maximum rank bound for the current node
        % Set to twice the maximum of the children's maximum rounding ranks
        max_rank_HTACA(i) = 2*max(max_rank(ch(1)),max_rank(ch(2)));

        % Cap the minimum rank bound by the minimum of:
        % - The computed min_rank_HTACA(i)
        % - The degrees of freedom of the first child (tree.freedom(ch(1)))
        % - The degrees of freedom of the second child (tree.freedom(ch(2)))
        min_rank_HTACA(i) = min([min_rank_HTACA(i),tree.freedom(ch(1)),tree.freedom(ch(2))]);

        % Cap the maximum rank bound by the minimum of:
        % - The computed min_rank_HTACA(i)
        % - The degrees of freedom of the first child (tree.freedom(ch(1)))
        % - The degrees of freedom of the second child (tree.freedom(ch(2)))
        max_rank_HTACA(i) = min([max_rank_HTACA(i),tree.freedom(ch(1)),tree.freedom(ch(2))]);
    end

end

function sample = random_sample(low, high, unavailable, sample_size)
%RANDOM_SAMPLE Uniformly sample integers from a bounded interval, avoiding duplicates.
%
%   This function randomly samples distinct integers from the interval [low, high],
%   while avoiding values listed in `unavailable`.
%
%   Inputs:
%       low         - lower bound (inclusive) of sampling range
%       high        - upper bound (inclusive) of sampling range
%       unavailable - vector of values that must be excluded from sampling
%       sample_size - desired number of values to sample
%
%   Output:
%       sample      - 1×k vector of sampled integers (k ≤ sample_size), such that
%                     each value lies in [low, high] and is not in `unavailable`
%
%   The function uses rejection sampling to ensure uniqueness and exclusion
%   of pre-specified unavailable values. If the number of available values 
%   is less than `sample_size`, the function returns as many as possible.

    sample = [];  % initialize output sample list

    % If no unavailable values are specified, draw the first sample immediately
    if isempty(unavailable)
        val = randi(high - low + 1) + low - 1;  % uniformly draw one integer from [low, high]
        sample = [sample, val];                % add to sample
        unavailable = [unavailable, val];      % update unavailable list
        % Ensure not to oversample beyond total available values
        num_samples = min([sample_size, (high - low) + 1]);
    else
        % Available pool is reduced by length(unavailable)
        num_samples = min([sample_size, (high - low) - length(unavailable) + 1]);
    end

    % Keep sampling until we reach the desired number of unique values
    while length(sample) < num_samples
        val = randi(high - low + 1) + low - 1;  % generate random integer in [low, high]
        if ~ismember(unavailable, val)         % reject if already in unavailable list
            sample = [sample, val];            % append new unique value
            unavailable = [unavailable, val];  % mark as unavailable for future steps
        end
    end
end

function pivot_set = initialize_index_set_cell(tree)


    pivot_set = cell(1,tree.N_node);
    for k = 2: tree.N_node
        pivot_set{k} = cell(1,1);
    end

end

function [v1,v2,varargout] = ind2sub_(siz,ndx)

    siz = double(siz);
    lensiz = numel(siz);
    if ~isreal(ndx)
        error(message('MATLAB:ind2sub:RealSubscript'));
    end
    
    nout = max(nargout,1);
    
    if nout > 2
        % Since lensiz is at least 2, attempt to pad siz only when nout > 2.
        if lensiz+1 < nout
            % In addition, we only use the first nout-1 elements of siz.
            % Therefore, we pad siz only when (nout-lensiz) > 1.
            siz = [siz ones(1,nout-lensiz)];
        end
        k = cumprod(siz);
        for i = nout:-1:3
            vi = rem(ndx-1, k(i-1)) + 1;
            vj = (ndx - vi)/k(i-1) + 1;
            varargout{i-2} = double(vj);
            ndx = vi;
        end
    end
    
    if nout >= 2
        vi = rem(ndx-1, siz(1)) + 1;
        v2 = double((ndx - vi)/siz(1) + 1);
        v1 = double(vi);
    else
        v1 = double(ndx);
    end

end

function opts = init_fourier_opts(opts)

    if ~isfield(opts, 'low_freq_K')
        opts.low_freq_K = 8;
    end

    opts.low_freq_K = max(1, round(opts.low_freq_K));

end
