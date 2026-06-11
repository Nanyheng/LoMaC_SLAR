function hist = state_hist_init(m, state0)
%STATE_HIST_INIT Initialize a fixed-size history buffer for multistep methods.
%
% m      : buffer length (= k+1 for BDFk)
% state0 : initial state at t0 (struct)

hist = struct();
hist.m    = m;
hist.head = 1;                 % index of current time level (n)
hist.size = 1;                 % number of valid stored states (<= m)
hist.buf  = repmat(state0, 1, m);  % preallocate struct array

% Put the initial state in the head position
hist.buf(hist.head) = state0;
end