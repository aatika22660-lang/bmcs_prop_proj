% TASK 02: Design the high-pass, notch and band-pass filters, apply them to real
% EEG in the order the BSP manual gives, split the clean signal into the five
% EEG bands, and check the spectrum before and after.
%
% Same method as BSP Lab 07 (butter, and reading a filter by its frequency
% response) and BSP Lab 11 (the high-pass -> notch -> band-pass order, the five
% bands, and judging the result from the frequency spectrum).

clc; clear all; close all;
params_propofol;
S = load(fullfile(outDir,'s01_cases.mat'));  pick = S.pick;

%% 2.1 load one recording and plot it
D1 = load(fullfile(caseDir, sprintf('case_%05d.mat', pick(1))));  D1 = D1.D;
Fs = D1.fs;                     % sampling frequency
t0 = D1.info.anestart;
t1 = D1.info.aneend;
mid = round((t0+t1)/2);
i0  = round((mid - D1.eeg_t0)*Fs) + 1;
eeg = double(D1.eeg(i0 : min(numel(D1.eeg), i0 + 60*Fs - 1)));
eeg(isnan(eeg)) = 0;
N = length(eeg);
start = 0;
endt = N/Fs-1/Fs;
t = start : 1/Fs : endt;

subplot(2,1,1); plot(t,eeg); xlim([0 endt]);
xlabel('time(s)');
ylabel('electrical amplitude');
title('raw EEG waveform')
%% frequency spectrum of raw EEG
Y1 = abs(fft(eeg));
f = linspace(0,Fs,length(Y1));
subplot(2,1,2); plot(f,Y1); xlim([0 Fs/2]);
title('frequency spectrum of raw EEG waveform')
xlabel('frequency(Hz)')
ylabel('|Y1(f)|')
pa_savefig_png(figDir, 2, 1, 'raw EEG and its spectrum');

%% 2.2 HIGH PASS FILTER (0.5 Hz) - removes baseline wander
fpH = fHigh;                    % pass band edge, Hz
wpH = fpH/(Fs/2)                % normalised corner: 0.5 Hz at 128 Hz = 0.0078

% WHY THIS DOES NOT USE buttord, AND WHY IT IS NOT num/den
% Lab 07 designs with buttord(wp,ws,rp,As) and then butter, and that works
% there because its filters sit at a normalised frequency of about 0.4. Ours
% sits at 0.0078, right next to DC, and two things go wrong:
%   1. buttord with Lab 07's specs (rp 0.1, As 50) asks for order 12 here
%   2. a Butterworth of any real order that close to DC, written as num and
%      den, has all its poles bunched at z = 1. MATLAB warns "matrix is close
%      to singular, RCOND = 1.9e-16" and filtfilt returns NaN
% So the order is fixed low, and the filter is carried in second-order
% sections, which is the standard way to filter near DC. It is still a
% Butterworth and still a high-pass at 0.5 Hz. Only the arithmetic changes.
nH = 2;
[zH,pH,kH]   = butter(nH, wpH, 'high');
[sos_hp,g_hp] = zp2sos(zH,pH,kH);
nH

%% 2.3 NOTCH FILTER (60 Hz mains) - removes power line interference
% fMains is set in params_propofol.m. Korea records at 60 Hz, Pakistan at 50 Hz.
if fMains + notchBW/2 < Fs/2
    f1 = (fMains - notchBW/2)/(Fs/2);
    f2 = (fMains + notchBW/2)/(Fs/2);
    [zN,pN,kN]    = butter(2,[f1 f2],'stop');
    [sos_nt,g_nt] = zp2sos(zN,pN,kN);
else
    sos_nt = [1 0 0 1 0 0]; g_nt = 1;      % pass everything through unchanged
    disp(['Mains at ', num2str(fMains), ' Hz is above Nyquist (', ...
          num2str(Fs/2), ' Hz). Nothing to notch out.'])
end

%% 2.4 BAND PASS FILTER (0.5-45 Hz) - keeps the EEG bands we work on
fpB = [fHigh min(fBandHigh, 0.95*Fs/2)];
wpB = fpB/(Fs/2);
% Second-order sections again: this band-pass has its lower edge at the same
% 0.0078 as the high-pass, so num/den is just as badly conditioned here.
[zB,pB,kB]    = butter(filtOrder,wpB,'bandpass');
[sos_bp,g_bp] = zp2sos(zB,pB,kB);

%% 2.5 all three filter responses on one figure
% freqz draws its own figure when you call it bare, which would be three more
% windows. It also guesses what you gave it from the shape of the argument, and
% a one-section filter is a 1-by-6 matrix that looks exactly like a numerator
% vector, so it guesses wrong and returns a response of a different length from
% the filters with more sections. pa_sos_response evaluates the sections
% directly, so all three come back the same length as fr and go on one figure.
fr = linspace(0, Fs/2, 512)';
Hh = pa_sos_response(sos_hp, g_hp, fr, Fs);
Hn = pa_sos_response(sos_nt, g_nt, fr, Fs);
Hb = pa_sos_response(sos_bp, g_bp, fr, Fs);

figure;
subplot(2,1,1);
plot(fr, 20*log10(abs(Hh)), 'b'); hold on;
plot(fr, 20*log10(abs(Hn)), 'r');
plot(fr, 20*log10(abs(Hb)), 'g');
grid on; ylim([-80 5]);
xlabel('frequency(Hz)');
ylabel('magnitude (dB)');
title('frequency response of the three filters');
legend('high pass 0.5 Hz', sprintf('notch %d Hz', fMains), ...
       sprintf('band pass %.1f-%.0f Hz', fHigh, fBandHigh), 'Location', 'best');
subplot(2,1,2);
plot(fr, unwrap(angle(Hh))*180/pi, 'b'); hold on;
plot(fr, unwrap(angle(Hn))*180/pi, 'r');
plot(fr, unwrap(angle(Hb))*180/pi, 'g');
grid on;
xlabel('frequency(Hz)');
ylabel('phase (degrees)');
title('phase response');
pa_savefig_png(figDir, 2, 2, 'all three filter responses');

%% 2.6 apply the chain in the manual's order
% filtfilt is used instead of filter so the filters add no phase shift. The only
% delay we want to count is the smoothing in task 05.
x1 = filtfilt(sos_hp, g_hp, eeg);    % high pass
x2 = filtfilt(sos_nt, g_nt, x1);     % notch
x3 = filtfilt(sos_bp, g_bp, x2);     % band pass
cln = x3;

% Nothing below should run on a signal that has gone non-finite.
if ~all(isfinite(cln))
    error(['The filter chain produced non-finite values. That means one of ' ...
           'the three filters is numerically unstable at this sampling rate ' ...
           '(Fs = %g Hz). Check the orders in sections 2.2 to 2.4.'], Fs);
end

figure;
subplot(2,1,1); plot(t,cln); xlim([0 endt]);
xlabel('time(s)');
ylabel('electrical amplitude');
title('EEG waveform after high pass, notch and band pass')
%% frequency spectrum of the filtered EEG
Y2 = abs(fft(cln));
subplot(2,1,2); plot(f,Y1,'b'); hold on; plot(f,Y2,'r'); xlim([0 Fs/2]);
title('frequency spectrum before and after filtering')
xlabel('frequency(Hz)')
ylabel('|Y(f)|')
legend('raw','filtered','Location','best')
pa_savefig_png(figDir, 2, 3, 'before and after the chain');

%% 2.7 the five EEG bands (BSP Lab 11)
% Each band is a band-pass of the already cleaned signal. These are not used by
% the controller - they are features for task 03 and evidence for the report.
% Lab 11 draws a separate figure per band. Five figures plus the three above is
% more windows than anyone will look at, so all five go on one figure here:
% waveform down the left, its spectrum down the right.
bn = fieldnames(bands);
nb = numel(bn);
figure;
for k = 1:nb
    bw = bands.(bn{k});
    hi = min(bw(2), 0.95*Fs/2);
    % Second-order sections here too. Delta is 0.5-4 Hz, which is as close to
    % DC as the high-pass was, so num/den would go singular the same way.
    [zk,pk,kk]    = butter(filtOrder, [bw(1) hi]/(Fs/2), 'bandpass');
    [sos_k, g_k]  = zp2sos(zk,pk,kk);
    xb = filtfilt(sos_k, g_k, cln);

    subplot(nb,2,2*k-1); plot(t,xb); xlim([0 endt]);
    ylabel([upper(bn{k}), ' (uV)']);
    if k == 1, title('waveform'); end
    if k == nb, xlabel('time(s)'); end

    Yb = abs(fft(xb));
    subplot(nb,2,2*k); plot(f,Yb); xlim([0 min(2*hi, Fs/2)]);
    ylabel('|Yb(f)|');
    if k == 1, title('frequency spectrum'); end
    if k == nb, xlabel('frequency(Hz)'); end
end
pa_savefig_png(figDir, 2, 4, 'the five EEG bands');

%% 2.8 put a number on what the chain removed
% Saying the figure "looks cleaner" is not evidence. These two numbers are.
[Pr, fw] = pa_psd_welch(eeg, Fs, 4, 0.5);
[Pc, ~ ] = pa_psd_welch(cln, Fs, 4, 0.5);
mMains = fw >= fMains-1 & fw <= fMains+1;
mDrift = fw <= 0.5;
powMainsRaw = trapz(fw(mMains),Pr(mMains));
powMainsCln = trapz(fw(mMains),Pc(mMains));
powDriftRaw = trapz(fw(mDrift),Pr(mDrift));
powDriftCln = trapz(fw(mDrift),Pc(mDrift));
fprintf('Mains power  %.3g -> %.3g  (%.1f %% removed)\n', powMainsRaw, powMainsCln, ...
        100*(1 - powMainsCln/max(eps,powMainsRaw)));
fprintf('Drift power  %.3g -> %.3g  (%.1f %% removed)\n', powDriftRaw, powDriftCln, ...
        100*(1 - powDriftCln/max(eps,powDriftRaw)));

%% 2.9 hand the same filters to the rest of the project
% pa_bsp_filters rebuilds exactly these three from params_propofol.m for whatever sampling
% rate a case arrives at, so tasks 03 and 05 do not repeat the design above.
p = struct('fHigh',fHigh,'fMains',fMains,'notchBW',notchBW, ...
           'fBandHigh',fBandHigh,'filtOrder',filtOrder);
F = pa_bsp_filters(Fs, p);
check = max(max(abs(F.sos_bp - sos_bp)));
fprintf('Band pass sections from pa_bsp_filters match this script to %.2g\n', check);

save(fullfile(outDir,'s02_clean.mat'), 'F', 'p', 'sos_hp','g_hp','sos_nt','g_nt', ...
     'sos_bp','g_bp','powMainsRaw','powMainsCln','powDriftRaw','powDriftCln');
