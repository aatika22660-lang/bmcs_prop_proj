function [Pxx, f] = pa_psd_welch(x, fs, winSec, overlapFr)
% PA_PSD_WELCH  Welch spectrum of one epoch, written out rather than called in,
% so it needs no toolbox beyond fft and matches the manual's own use of fft.
% The epoch is cut into overlapping sub-windows, each one windowed and
% transformed, and the results averaged. Averaging is what makes a short noisy
% segment usable - a single fft of two seconds of EEG is far too rough.
x = double(x(:));
x = x - mean(x);
N = round(winSec*fs);
if N > numel(x), N = numel(x); end
step = max(1, round(N*(1-overlapFr)));
w    = 0.5*(1 - cos(2*pi*(0:N-1)'/(N-1)));   % Hann window, written out
if N == 1, w = 1; end
U    = sum(w.^2)/N;                 % window power, keeps the scaling honest
nfft = 2^nextpow2(N);
f    = (0:nfft/2)' * fs/nfft;
Pxx  = zeros(numel(f),1);
m    = 0;
for i = 1:step:(numel(x)-N+1)
    seg = x(i:i+N-1) .* w;
    X   = fft(seg, nfft);
    P   = (abs(X(1:nfft/2+1)).^2) / (fs*N*U);
    P(2:end-1) = 2*P(2:end-1);      % one-sided
    Pxx = Pxx + P;
    m   = m + 1;
end
if m > 0, Pxx = Pxx/m; else, Pxx = nan(size(f)); end
end
