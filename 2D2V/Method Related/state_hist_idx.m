function idx = state_hist_idx(hist, j)
%STATE_HIST_IDX Return the buffer index for u^{n-j}.
%
% j = 0 -> current state (n)
% j = 1 -> previous (n-1)
% ...
% Require that j <= hist.size-1 (startup not finished otherwise)

if j > hist.size - 1
    error('state_hist_idx:NotEnoughHistory', ...
          'Need history level j=%d, but only %d states available.', j, hist.size);
end

% head corresponds to j=0; go backward j steps cyclically
idx = mod(hist.head - 1 - j, hist.m) + 1;
end