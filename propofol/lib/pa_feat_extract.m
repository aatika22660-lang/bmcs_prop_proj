function [v, names] = pa_feat_extract(x, Fs, p)
% PA_FEAT_EXTRACT  Features of one epoch: band powers, alpha/beta ratio,
% spectral entropy and SEF95. Lab 12 names the first three.
% v = pa_feat_extract(x, Fs, p)

[Pxx, f] = pa_psd_welch(x, Fs, p.subWinSec, p.overlapFr);

bn = fieldnames(p.bands);
v = []; names = {};
tot = trapz(f, Pxx);
if tot <= 0 || isnan(tot), tot = eps; end

% band power, as the area under the PSD across each band
for k = 1:numel(bn)
    bw = p.bands.(bn{k});
    m  = f >= bw(1) & f <= bw(2);
    bp = trapz(f(m), Pxx(m));
    v(end+1,1) = log(bp + eps);                 %#ok<AGROW>
    names{end+1} = ['log ' bn{k}];              %#ok<AGROW>
    v(end+1,1) = bp/tot;                        %#ok<AGROW>
    names{end+1} = [bn{k} ' fraction'];         %#ok<AGROW>
end

% alpha/beta ratio
ma = f >= p.bands.alpha(1) & f <= p.bands.alpha(2);
mb = f >= p.bands.beta(1)  & f <= p.bands.beta(2);
v(end+1,1) = log((trapz(f(ma),Pxx(ma)) + eps) / (trapz(f(mb),Pxx(mb)) + eps));
names{end+1} = 'log alpha/beta';

% spectral entropy, normalised to 0..1
me = f >= p.entropyBand(1) & f <= p.entropyBand(2);
P = Pxx(me); P = P/(sum(P) + eps); P(P <= 0) = eps;
v(end+1,1) = -sum(P.*log(P)) / log(numel(P));
names{end+1} = 'spectral entropy';

% spectral edge frequency, interpolated off the 2 Hz spectrum grid
c = cumtrapz(f, Pxx); c = c/(c(end) + eps);
i = find(c >= p.sefFrac, 1);
if isempty(i)
    sef = f(end);
elseif i == 1
    sef = f(1);
else
    sef = f(i-1) + (p.sefFrac - c(i-1))/(c(i) - c(i-1) + eps) * (f(i) - f(i-1));
end
v(end+1,1) = sef;
names{end+1} = 'SEF95';
end
