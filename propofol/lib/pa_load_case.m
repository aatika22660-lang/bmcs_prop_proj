function D = pa_load_case(caseid, cases, trks, cacheDir)
% PA_LOAD_CASE  Download the tracks we need for one case and package them.
% D has: caseid, info, fs, eeg_t0, eeg, and one struct (t, v) per numeric track.
if nargin < 4, cacheDir = fullfile('cases','raw'); end
names  = {'BIS/EEG1_WAV','BIS/BIS','BIS/SQI','BIS/SR','BIS/EMG','BIS/SEF', ...
          'Orchestra/PPF20_CE','Orchestra/PPF20_RATE','Solar8000/ART_MBP'};
fields = {'eeg','bis_ref','sqi','sr_ref','emg_ref','sef_ref', ...
          'Ce_real','u_real','MAP_real'};
D.caseid = caseid;
D.info   = cases(cases.caseid == caseid, :);
D.fs     = 128;
D.eeg_t0 = 0;
D.eeg    = [];
for k = 1:numel(names)
    row = find(trks.caseid == caseid & strcmp(trks.tname, names{k}), 1);
    if isempty(row), D.(fields{k}) = []; continue; end
    T = pa_fetch_vitaldb(char(trks.tid(row)), cacheDir);
    t = T{:,1};  v = T{:,2};
    if strcmp(names{k}, 'BIS/EEG1_WAV')
        % a waveform track stores start, interval and end in its first rows
        dt = t(2);
        if ~isnan(dt) && dt > 0, D.fs = round(1/dt); end
        if ~isnan(t(1)), D.eeg_t0 = t(1); end
        D.eeg = v;
    else
        D.(fields{k}) = struct('t', t, 'v', v);
    end
end
end
