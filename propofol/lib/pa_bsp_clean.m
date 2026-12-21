function y = pa_bsp_clean(x, F)
% PA_BSP_CLEAN  Apply the chain in the order the manual gives: high-pass, notch,
% then band-pass. filtfilt is used so the filters add no phase shift of their
% own - the only delay we want to count is the smoothing in task05.
% F comes from pa_bsp_filters and carries the filters as second-order sections.
x = double(x(:));
x(isnan(x)) = 0;
y = filtfilt(F.sos_hp, F.g_hp, x);
y = filtfilt(F.sos_nt, F.g_nt, y);
y = filtfilt(F.sos_bp, F.g_bp, y);
if ~all(isfinite(y))
    error(['pa_bsp_clean produced non-finite values at fs = %g Hz. One of the ' ...
           'filters in pa_bsp_filters is unstable at this sampling rate.'], F.fs);
end
end
