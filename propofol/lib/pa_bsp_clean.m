function y = pa_bsp_clean(x, F)
% PA_BSP_CLEAN  Apply the chain in the order the manual gives: high-pass, notch,
% then band-pass. filtfilt is used so the filters add no phase shift of their own
% - the only delay we want to count is the smoothing in task05.
x = double(x(:));
x(isnan(x)) = 0;
y = filtfilt(F.hp_b, F.hp_a, x);
y = filtfilt(F.nt_b, F.nt_a, y);
y = filtfilt(F.bp_b, F.bp_a, y);
end
