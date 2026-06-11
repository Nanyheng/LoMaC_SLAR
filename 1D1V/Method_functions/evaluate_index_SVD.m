function A_val = evaluate_index_SVD(SVD, i, j)
%EVALUATE_INDEX_SVD  Evaluate one matrix entry from its SVD factors.
%
%   A_val = EVALUATE_INDEX_SVD(SVD, i, j) computes the (i,j)-th entry of
%   the matrix approximated by the singular value decomposition (SVD),
%   without explicitly reconstructing the full matrix.
%
%   INPUTS:
%       SVD - struct containing SVD factors:
%             .U : (m×r) left singular vectors
%             .S : (r×1) vector of singular values
%             .V : (n×r) right singular vectors
%       i   - row index (scalar or vector of indices)
%       j   - column index (scalar or vector of indices)
%
%   OUTPUT:
%       A_val - scalar (or vector) entry/entries of the reconstructed
%               matrix at position(s) (i,j).
%
%   METHOD:
%       For a standard SVD:
%           A ≈ U * diag(S) * V'
%
%       So the (i,j)-th entry is:
%           A(i,j) = Σ_k  U(i,k) * S(k) * V(j,k)
%
%       Implementation uses elementwise products:
%           (U(i,:) .* S') .* V(j,:)
%       then sums over k to collapse the rank dimension.
%

    % Compute the dot product form:
    % sum_k U(i,k) * S(k) * V(j,k)
    A_val = sum((SVD.U(i,:) .* SVD.S') .* SVD.V(j,:), 2);

end
