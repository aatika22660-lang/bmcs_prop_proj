function H = pa_sos_response(sos, g, f, fs)
% PA_SOS_RESPONSE  Frequency response of a filter held as second-order sections.
%   H = pa_sos_response(sos, g, f, fs)
%   sos  L-by-6 matrix from zp2sos, one row per section [b0 b1 b2 a0 a1 a2]
%   g    the scalar gain zp2sos returns alongside it
%   f    the frequencies to evaluate at, in Hz
%   fs   sampling frequency, Hz
%
% WHY THIS EXISTS INSTEAD OF JUST CALLING freqz
% freqz decides what you handed it by looking at the shape of the first
% argument. A filter with one section is a 1-by-6 matrix, which is also a
% perfectly good numerator vector, so freqz guesses wrong and hands back a
% response of a different length from the ones with more sections. Plotting
% them on the same axes then fails. Evaluating the sections directly removes
% the guess. The arithmetic is the definition of a digital filter's response:
% each section is a ratio of two quadratics in z^-1, and the sections multiply.
w  = 2*pi*f(:)/fs;
zi = exp(-1i*w);                 % this is z^-1 on the unit circle
H  = g * ones(size(zi));
for k = 1:size(sos,1)
    b = sos(k,1:3);
    a = sos(k,4:6);
    num = b(1) + b(2)*zi + b(3)*zi.^2;
    den = a(1) + a(2)*zi + a(3)*zi.^2;
    H = H .* (num ./ den);
end
end
