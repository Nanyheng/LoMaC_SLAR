function hist = state_hist_push(hist, state_new)
%STATE_HIST_PUSH Push a new state into the ring buffer as the new "current" level.

% Move head forward by one slot in a cyclic way
hist.head = mod(hist.head, hist.m) + 1;

% Overwrite the slot at new head with the new current state
hist.buf(hist.head) = state_new;

% Update valid size (for startup phase)
hist.size = min(hist.size + 1, hist.m);
end