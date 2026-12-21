function out = pa_hill(Ce, H, inverse)
% PA_HILL  Effect-site concentration to depth index, and back.
% H has E0 (awake value), Emax (how far the drug can push it down),
% Ce50 (concentration for half the effect) and g (how steep the curve is).
if nargin < 3, inverse = false; end
if ~inverse
    out = H.E0 - H.Emax .* (Ce.^H.g) ./ (H.Ce50.^H.g + Ce.^H.g);
else
    idx = Ce;                                   % here the input is an index
    r = (H.E0 - idx) ./ max(eps, H.Emax - (H.E0 - idx));
    out = H.Ce50 .* r.^(1/H.g);
end
end
