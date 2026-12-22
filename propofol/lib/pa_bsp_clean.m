function y = pa_bsp_clean(x, F)
% PA_BSP_CLEAN  Apply the chain in the order the manual gives: high-pass, notch,
% then band-pass. filtfilt is used so the filters add no phase shift of their
% own - the only delay we want to count is the smoothing in task05.
% F comes from pa_bsp_filters and carries the filters as second-order sections.
persistent warningSilenced

% MATLAB warns that filtfilt(sections, gain, x) could also be read as
% filtfilt(num, den, x). It reads it the way we mean, so the warning says
% nothing useful - but there is one per filter per case, which buries the real
% output. The identifier is caught here on the first call, from a throwaway
% filter run, and that one warning is switched off for the rest of the session.
% Nothing else is silenced, and the identifier is never hard-coded.
if isempty(warningSilenced)
    lastwarn('');
    filtfilt(F.sos_hp, F.g_hp, zeros(64,1));
    [~, wid] = lastwarn;
    if ~isempty(wid), warning('off', wid); end
    warningSilenced = true;
end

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
