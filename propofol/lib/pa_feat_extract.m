function [v, names] = pa_feat_extract(Pxx, f, p)
% PA_FEAT_EXTRACT  Turn one epoch's spectrum into the features Lab 12 lists:
% band powers, a ratio, spectral entropy and the spectral edge frequency.
bn = fieldnames(p.bands);
v = []; names = {};
tot = trapz(f, Pxx);
if tot <= 0 || isnan(tot), tot = eps; end
for k = 1:numel(bn)
    bw = p.bands.(bn{k});
    m  = f >= bw(1) & f <= bw(2);
    bp = trapz(f(m), Pxx(m));
    v(end+1,1) = log(bp + eps);                 %#ok<AGROW>
    names{end+1} = ['log ' bn{k}];              %#ok<AGROW>
    v(end+1,1) = bp/tot;                        %#ok<AGROW>
    names{end+1} = [bn{k} ' fraction'];         %#ok<AGROW>
end
% alpha over beta: a standard depth marker
ma = f >= p.bands.alpha(1) & f <= p.bands.alpha(2);
mb = f >= p.bands.beta(1)  & f <= p.bands.beta(2);
v(end+1,1) = log((trapz(f(ma),Pxx(ma)) + eps) / (trapz(f(mb),Pxx(mb)) + eps));
names{end+1} = 'log alpha/beta';
% spectral entropy over the chosen band, normalised to 0..1
me = f >= p.entropyBand(1) & f <= p.entropyBand(2);
P  = Pxx(me); P = P/ (sum(P) + eps);
P(P <= 0) = eps;
v(end+1,1) = -sum(P.*log(P)) / log(numel(P));
names{end+1} = 'spectral entropy';
% spectral edge frequency
c = cumtrapz(f, Pxx); c = c/(c(end) + eps);
i = find(c >= p.sefFrac, 1);
if isempty(i), i = numel(f); end
v(end+1,1) = f(i);
names{end+1} = 'SEF95';
end
