function T = pa_fetch_vitaldb(endpoint, cacheDir)
% PA_FETCH_VITALDB  Download one VitalDB web API endpoint and return it as a table.
%   T = pa_fetch_vitaldb('cases')  clinical information for every case
%   T = pa_fetch_vitaldb('trks')   every track in every case (caseid, tname, tid)
%   T = pa_fetch_vitaldb(tid)      one track, using a tid from the trks table
% The CSV is cached, so nothing is downloaded twice.
if nargin < 2, cacheDir = fullfile('cases','raw'); end
if ~exist(cacheDir,'dir'), mkdir(cacheDir); end
endpoint = char(endpoint);
csvFile  = fullfile(cacheDir, [endpoint '.csv']);
if ~isfile(csvFile)
    tmp = [tempname '.gz'];
    websave(tmp, ['https://api.vitaldb.net/' endpoint], weboptions('Timeout',300));
    fid = fopen(tmp,'r'); magic = fread(fid,2,'uint8')'; fclose(fid);
    if isequal(magic,[31 139])          % gzip
        out = gunzip(tmp, cacheDir);
        movefile(out{1}, csvFile);
        delete(tmp);
    else                                % already plain CSV
        movefile(tmp, csvFile);
    end
end
if strcmp(endpoint,'trks')
    opts = detectImportOptions(csvFile);
    opts = setvartype(opts,'tid','string');   % track ids must stay text
    T = readtable(csvFile, opts);
else
    T = readtable(csvFile);
end
end
