function A = full_svd(SVD)
%FULL_SVD  Reconstruct a matrix from an SVD factorization stored in a struct.
%
%   A = FULL_SVD(SVD) rebuilds the matrix approximation from the fields of
%   a singular value decomposition (SVD).
%
%   INPUT:
%       SVD - struct with fields:
%             .U  (m×r) left singular vectors
%             .S  singular values
%                  • if vector of length r → treated as diagonal entries
%                  • if (r×r) diagonal matrix → used directly
%             .V  (n×r) right singular vectors
%
%   OUTPUT:
%       A   - (m×n) reconstructed matrix, i.e. U * Σ * V'
%
%   EXAMPLES:
%       % Case 1: S stored as a vector
%       SVD.U = rand(5,3); 
%       SVD.S = [3;2;1]; 
%       SVD.V = rand(4,3);
%       A1 = full_svd(SVD);
%
%       % Case 2: S stored as a diagonal matrix
%       SVD.S = diag([3 2 1]);
%       A2 = full_svd(SVD);
%

    if isvector(SVD.S)
        % Multiply each column of U by the corresponding singular value,
        % then combine with V
        A = SVD.U * (SVD.S(:) .* SVD.V');  
    else
        % Standard reconstruction if S is a full diagonal matrix
        A = SVD.U * SVD.S * SVD.V';
    end

end
