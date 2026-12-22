function M = pa_metrics(S, p)
% PA_METRICS  The numbers the comparison table is built from.
% Stated plainly because they are not all the textbook definitions:
%   rise    first time the index comes within the settle band of the target
%   settle  last time it leaves that band
%   over    how far past the target it went, measured downward (deeper)
%   mae     mean absolute error once the first five minutes are over
e = S.idx - S.target;
inBand = abs(e) <= p.settleBand;
i = find(inBand, 1);
if isempty(i), M.rise = NaN; else, M.rise = S.t(i); end
j = find(~inBand, 1, 'last');
if isempty(j), M.settle = S.t(1); else, M.settle = S.t(min(j+1,numel(S.t))); end
M.over    = max(0, max(S.target - S.idx));
late      = S.t > 5;
M.mae     = mean(abs(e(late)));
M.sse     = mean(e(S.t > S.t(end)-5));
M.drug    = sum(S.u)*p.Ts;
M.jitter  = std(diff(S.u));
M.minIdx  = min(S.idx);
M.minMAP  = min(S.MAP);
M.belowMAP= sum(S.MAP < p.MAPfloor)*p.Ts;
M.tooDeep = sum(S.idx < 40)*p.Ts;
end
