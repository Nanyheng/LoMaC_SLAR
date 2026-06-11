function s = state_hist_get(hist, j)
%STATE_HIST_GET Get state at time level n-j.

idx = state_hist_idx(hist, j);
s = hist.buf(idx);
end