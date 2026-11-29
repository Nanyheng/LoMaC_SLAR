function weight = lomac_weight_1d(u)
%LOMAC_WEIGHT_1D Orient the leading velocity vector and impose a positive floor.
% The SVD vector has an arbitrary global sign. Orient its largest-magnitude
% entry positively, then floor negative and small entries without reflection.
    u = u(:);
    [peak,pivot] = max(abs(u));
    assert(all(isfinite(u)) && peak > 0, 'lomac:InvalidWeight', ...
        'The leading velocity vector must be finite and nonzero.');
    u = sign(u(pivot))*u;
    weight = max(u,1e-12*peak);
end
