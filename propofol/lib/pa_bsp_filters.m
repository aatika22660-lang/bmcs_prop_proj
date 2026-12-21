function F = pa_bsp_filters(fs, p)
% PA_BSP_FILTERS  Build the three filters the BSP manual teaches, in its order:
% high-pass for drift, notch for the mains, band-pass for the band of interest.
% p is the struct of parameters built in params_propofol.m (fHigh, fMains, notchBW,
% fBandHigh, filtOrder).
nyq = fs/2;
% 1. high-pass, removes baseline wander
[F.hp_b, F.hp_a] = butter(p.filtOrder, p.fHigh/nyq, 'high');
% 2. notch, removes mains interference (band-stop, so no extra toolbox needed)
f1 = (p.fMains - p.notchBW/2)/nyq;
f2 = (p.fMains + p.notchBW/2)/nyq;
if f2 < 1
    [F.nt_b, F.nt_a] = butter(2, [f1 f2], 'stop');
else                       % mains sits above Nyquist, nothing to remove
    F.nt_b = 1; F.nt_a = 1;
end
% 3. band-pass, keeps the EEG bands we care about
hi = min(p.fBandHigh, 0.95*nyq);
[F.bp_b, F.bp_a] = butter(p.filtOrder, [p.fHigh hi]/nyq, 'bandpass');
F.fs = fs;
end
