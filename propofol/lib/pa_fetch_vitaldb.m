function T = pa_fetch_vitaldb(endpoint, cacheDir)
% PA_FETCH_VITALDB  Download one VitalDB web API endpoint and return it as a table.
%   T = pa_fetch_vitaldb('cases')  clinical information for every case
%   T = pa_fetch_vitaldb('trks')   every track in every case (caseid, tname, tid)
%   T = pa_fetch_vitaldb(tid)      one track, using a tid from the trks table
% The CSV is cached, so nothing is downloaded twice.
%
% ON THE GZIP PROBLEM
% The track endpoints answer with a gzip stream made of several members joined
% together. MATLAB's websave decodes gzip itself and refuses that, with
%   "Multi-member gzip response not supported"
% so the download below asks the server for Accept-Encoding: identity, which
% means "send it to me uncompressed and do not encode anything". If the server
% ignores that, curl is tried next, and if what lands is still gzip it is
% decompressed with the system gzip, which does handle joined members.
if nargin < 2, cacheDir = fullfile('cases','raw'); end
if ~exist(cacheDir,'dir'), mkdir(cacheDir); end
endpoint = char(endpoint);
csvFile  = fullfile(cacheDir, [endpoint '.csv']);

if ~isfile(csvFile)
    url = ['https://api.vitaldb.net/' endpoint];
    tmp = [tempname '.dat'];
    ok  = false;

    % 1. websave, asking the server not to encode the response
    try
        opts = weboptions('Timeout', 300, 'ContentType', 'binary', ...
                          'HeaderFields', {'Accept-Encoding', 'identity'});
        websave(tmp, url, opts);
        ok = pa_nonempty(tmp);
    catch
        ok = false;
    end

    % 2. curl, same request, outside MATLAB's own HTTP stack
    if ~ok
        cmd = sprintf('curl -sS -L -H "Accept-Encoding: identity" -o "%s" "%s"', tmp, url);
        [st, msg] = system(cmd);
        ok = (st == 0) && pa_nonempty(tmp);
        if ~ok && st ~= 0
            fprintf(2, 'curl said: %s\n', strtrim(msg));
        end
    end

    % 3. curl again, letting it decompress whatever it is given
    if ~ok
        cmd = sprintf('curl -sS -L --compressed -o "%s" "%s"', tmp, url);
        [st, ~] = system(cmd);
        ok = (st == 0) && pa_nonempty(tmp);
    end

    if ~ok
        error(['Could not download %s\n' ...
               'Check the internet connection, then open %s in a browser. ' ...
               'If that works, the problem is MATLAB''s HTTP stack and not the ' ...
               'network: download the file by hand and save it as %s'], ...
               url, url, csvFile);
    end

    % what landed may be plain CSV or still gzip - look at the first two bytes
    fid = fopen(tmp, 'r'); magic = fread(fid, 2, 'uint8')'; fclose(fid);
    if isequal(magic, [31 139])                 % gzip
        done = false;
        try                                     % MATLAB's gunzip first
            out = gunzip(tmp, cacheDir);
            if pa_nonempty(out{1})
                movefile(out{1}, csvFile); done = true;
            end
        catch
            done = false;
        end
        if ~done                                % system gzip reads joined members
            [st, ~] = system(sprintf('gzip -dc "%s" > "%s"', tmp, csvFile));
            if st ~= 0 || ~pa_nonempty(csvFile)
                error('Downloaded %s but could not decompress it.', url);
            end
        end
        if isfile(tmp), delete(tmp); end
    else                                        % already plain CSV
        movefile(tmp, csvFile);
    end
end

% A VitalDB track CSV is headed with the track's own name, like BIS/BIS or
% Solar8000/ART_MBP. A slash is not legal in a MATLAB variable name, so
% readtable renames the column and warns about it every single time. We do not
% read the table by column name anywhere, so the warning says nothing useful and
% there is one per track per case. Switch it off here and put it back after.
ws = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
restoreWarning = onCleanup(@() warning(ws));

if strcmp(endpoint, 'trks')
    opts = detectImportOptions(csvFile);
    opts = setvartype(opts, 'tid', 'string');   % track ids must stay text
    T = readtable(csvFile, opts);
else
    T = readtable(csvFile);
end
end

function tf = pa_nonempty(f)
% True when the file exists and has something in it.
d  = dir(f);
tf = ~isempty(d) && d(1).bytes > 0;
end
