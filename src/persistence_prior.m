function vhat=persistence_prior(v,observed)
% At each time use the most recent earlier observed voltage, even across gaps.
v=v(:);observed=logical(observed(:));
assert(numel(v)==numel(observed)&&observed(1)&&all(isfinite(v(observed))));
idx=cummax((1:numel(v))'.*double(observed));
vhat=[v(1);v(idx(1:end-1))];
end
