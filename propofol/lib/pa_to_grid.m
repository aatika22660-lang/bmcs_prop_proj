function vg = pa_to_grid(s, tg)
% PA_TO_GRID  Put a numeric track (fields t, v) on the time grid tg, sample and hold.
% Anything outside the track's own range comes back NaN.
if isempty(s), vg = nan(size(tg)); return; end
ok = ~isnan(s.v) & ~isnan(s.t);
if ~any(ok), vg = nan(size(tg)); return; end
[tu, iu] = unique(s.t(ok));
v = s.v(ok); v = v(iu);
vg = interp1(tu, v, tg, 'previous');
end
