function F = pa_bsp_filters(fs, p)
% PA_BSP_FILTERS  Build the three filters the BSP manual teaches, in its order:
% high-pass for drift, notch for the mains, band-pass for the band of interest.
% p is the struct of parameters built in params_propofol.m (fHigh, fMains,
% notchBW, fBandHigh, filtOrder).
%
% All three come back as second-order sections rather than num/den. The reason
% is in task02 section 2.2: the high-pass corner is 0.5 Hz against a 128 Hz
% sampling rate, a normalised frequency of 0.0078, and a Butterworth that close
% to DC written as num/den puts every pole on top of z = 1. MATLAB warns that
% the matrix is close to singular and filtfilt returns NaN. Second-order
% sections are the standard fix and change nothing about the filters themselves.
nyq = fs/2;

% 1. high-pass, removes baseline wander. Order fixed low on purpose.
[z1,p1,k1] = butter(2, p.fHigh/nyq, 'high');
[F.sos_hp, F.g_hp] = zp2sos(z1,p1,k1);

% 2. notch, removes mains interference (band-stop, so no extra toolbox needed)
f1 = (p.fMains - p.notchBW/2)/nyq;
f2 = (p.fMains + p.notchBW/2)/nyq;
if f2 < 1
    [z2,p2,k2] = butter(2, [f1 f2], 'stop');
    [F.sos_nt, F.g_nt] = zp2sos(z2,p2,k2);
else                       % mains sits above Nyquist, nothing to remove
    F.sos_nt = [1 0 0 1 0 0];  F.g_nt = 1;
end

% 3. band-pass, keeps the EEG bands we care about
hi = min(p.fBandHigh, 0.95*nyq);
[z3,p3,k3] = butter(p.filtOrder, [p.fHigh hi]/nyq, 'bandpass');
[F.sos_bp, F.g_bp] = zp2sos(z3,p3,k3);

F.fs = fs;
end
