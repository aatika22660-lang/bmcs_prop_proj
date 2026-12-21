% TASK 02: Design the high-pass, notch and band-pass filters, apply them to real
% EEG in the order the BSP manual gives, split the clean signal into the five
% EEG bands, and check the spectrum before and after.
%
% Same method as BSP Lab 07 (buttord, butter, freqz) and BSP Lab 11 (the
% high-pass -> notch -> band-pass order, the five bands, and judging the result
% from the frequency spectrum).

clc; clear all; close all;
params_propofol;
S = load(fullfile(outDir,'s01_cases.mat'));  pick = S.pick;

%% 2.1 Load one recording and plot it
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
xlabel('Time(s)');
ylabel('Electrical Amplitude');
title('Raw EEG waveform')
%% frequency spectrum of raw EEG
Y1 = abs(fft(eeg));
f = linspace(0,Fs,length(Y1));
subplot(2,1,2); plot(f,Y1); xlim([0 Fs/2]);
title('Frequency Spectrum of Raw EEG waveform')
xlabel('Frequency(Hz)')
ylabel('|Y1(f)|')
pa_savefig_png(figDir, 2, 1, 'raw EEG and its spectrum');

%% 2.2 HIGH PASS FILTER (0.5 Hz) - removes baseline wander
fpH = fHigh;                    % pass band edge, Hz
fsH = fHigh/2;                  % stop band edge, Hz
rp  = 0.1;                      % pass band ripple, dB
As  = 50;                       % stop band attenuation, dB
wpH = fpH/(Fs/2);
wsH = fsH/(Fs/2);
[nH,wnH] = buttord(wpH,wsH,rp,As);
[b_hp,a_hp] = butter(nH,wnH,'high');
nH
figure;
freqz(b_hp,a_hp,500,Fs);
title('Frequency Response of the High Pass Butterworth Filter');
pa_savefig_png(figDir, 2, 2, 'high pass response');

%% 2.3 NOTCH FILTER (60 Hz mains) - removes power line interference
% fMains is set in params_propofol.m. Korea records at 60 Hz, Pakistan at 50 Hz.
if fMains + notchBW/2 < Fs/2
    f1 = (fMains - notchBW/2)/(Fs/2);
    f2 = (fMains + notchBW/2)/(Fs/2);
    [b_nt,a_nt] = butter(2,[f1 f2],'stop');
    figure;
    freqz(b_nt,a_nt,500,Fs);
    title('Frequency Response of the Notch Filter');
    pa_savefig_png(figDir, 2, 3, 'notch response');
else
    b_nt = 1; a_nt = 1;
    disp(['Mains at ', num2str(fMains), ' Hz is above Nyquist (', ...
          num2str(Fs/2), ' Hz). Nothing to notch out.'])
end

%% 2.4 BAND PASS FILTER (0.5-45 Hz) - keeps the EEG bands we work on
fpB = [fHigh min(fBandHigh, 0.95*Fs/2)];
wpB = fpB/(Fs/2);
[b_bp,a_bp] = butter(filtOrder,wpB,'bandpass');
figure;
freqz(b_bp,a_bp,500,Fs);
title('Frequency Response of the Band Pass Butterworth Filter');
pa_savefig_png(figDir, 2, 4, 'band pass response');

%% 2.5 Apply the chain in the manual's order
% filtfilt is used instead of filter so the filters add no phase shift. The only
% delay we want to count is the smoothing in task 05.
x1 = filtfilt(b_hp, a_hp, eeg);      % high pass
x2 = filtfilt(b_nt, a_nt, x1);       % notch
x3 = filtfilt(b_bp, a_bp, x2);       % band pass
cln = x3;

figure;
subplot(2,1,1); plot(t,cln); xlim([0 endt]);
xlabel('Time(s)');
ylabel('Electrical Amplitude');
title('EEG waveform after high pass, notch and band pass')
%% frequency spectrum of the filtered EEG
Y2 = abs(fft(cln));
subplot(2,1,2); plot(f,Y1,'b'); hold on; plot(f,Y2,'r'); xlim([0 Fs/2]);
title('Frequency Spectrum Before and After Filtering')
xlabel('Frequency(Hz)')
ylabel('|Y(f)|')
legend('Raw','Filtered','Location','best')
pa_savefig_png(figDir, 2, 5, 'spectrum before and after');

%% 2.6 The five EEG bands (BSP Lab 11)
% Each band is a band-pass of the already cleaned signal. These are not used by
% the controller - they are features for task 03 and evidence for the report.
bn = fieldnames(bands);
for k = 1:numel(bn)
    bw = bands.(bn{k});
    hi = min(bw(2), 0.95*Fs/2);
    [bk,ak] = butter(filtOrder, [bw(1) hi]/(Fs/2), 'bandpass');
    xb = filtfilt(bk, ak, cln);
    figure;
    subplot(2,1,1); plot(t,xb); xlim([0 endt]);
    xlabel('Time(s)');
    ylabel('Electrical Amplitude');
    title(['Waveform for ', upper(bn{k}), ' band'])
    % frequency spectrum of this band
    Yb = abs(fft(xb));
    subplot(2,1,2); plot(f,Yb); xlim([0 min(2*hi, Fs/2)]);
    title(['Frequency Spectrum of ', upper(bn{k}), ' waveform'])
    xlabel('Frequency(Hz)')
    ylabel('|Yb(f)|')
    pa_savefig_png(figDir, 2, 5+k, [bn{k} ' band']);
end

%% 2.7 Put a number on what the chain removed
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

%% 2.8 Hand the same filters to the rest of the project
% pa_bsp_filters rebuilds exactly these three from params_propofol.m for whatever sampling
% rate a case arrives at, so tasks 03 and 05 do not repeat the design above.
p = struct('fHigh',fHigh,'fMains',fMains,'notchBW',notchBW, ...
           'fBandHigh',fBandHigh,'filtOrder',filtOrder);
F = pa_bsp_filters(Fs, p);
check = max(abs(F.bp_b(:) - b_bp(:)));
fprintf('Band pass coefficients from pa_bsp_filters match this script to %.2g\n', check);

save(fullfile(outDir,'s02_clean.mat'), 'F', 'p', 'b_hp','a_hp','b_nt','a_nt', ...
     'b_bp','a_bp','powMainsRaw','powMainsCln','powDriftRaw','powDriftCln');
