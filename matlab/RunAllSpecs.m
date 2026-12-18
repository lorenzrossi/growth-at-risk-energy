%% RunAllSpecs.m - run every GaR script for the main and robustness specs
%
% Runs, for each spec below, the NGPI, Gas, Brent and NOPI main and
% exploratory scripts, the pre-2020 SUB scripts and the country scripts.
%   main       : IP lag + price + COVID dummy           (tag '')
%   robustness : IP lag + price + CISS + COVID dummy    (tag '_CISS')
% Each script reads the spec from appdata (see the switches at its top), so
% its own defaults are untouched when it is run on its own. Each run happens
% inside a function, so the scripts' own 'clear' cannot wipe this loop.
% A failing script is logged and skipped; the summary is printed at the end
% and the full output is written to RunAllSpecs_log.txt.
%
% Runtime: the density matching in the Main scripts is slow on the first
% run of a spec; later runs load the cached ResMatch_*<tag>_H*.mat files.

clear; close all; clc
cd(fileparts(mfilename('fullpath')));   % scripts use paths relative to codice_ipgas

% Specs to run: [useCovidDummy, useCISS]
specs = [true, false;    % main
         true, true];    % robustness with CISS
% Add [false, false] to also run without the COVID dummy (tag '_noDUM').

% Scripts to run, by group (comment out a line to skip it)
scripts = {
    % main density results
    'MainIPNGPI'
    'MainIPGas'
    'MainIPBrent'
    'MainIPNOPI'
    % exploratory / static quantile regressions
    'ExploratoryAndFit_NGPI'
    'ExploratoryAndFit'
    'ExploratoryAndFitBP'
    'ExploratoryAndFitNOPI'
    % pre-2020 subsample
    'SUB_NGPI'
    'SUB_analysis'
    'SUB_BP'
    % countries
    'Germany'
    'Italy'
    'France'
    };

logFile = 'RunAllSpecs_log.txt';
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);
cleanupObj = onCleanup(@() resetSpec());   % also runs on Ctrl+C or an error

nRuns = size(specs, 1) * numel(scripts);
summary = cell(nRuns, 5);   % script, tag, status, minutes, message
k = 0;
tAll = tic;
for js = 1:size(specs, 1)
    useCovidDummy = specs(js, 1);
    useCISS       = specs(js, 2);
    tag = specName(useCovidDummy, useCISS);
    for jf = 1:numel(scripts)
        k = k + 1;
        name = scripts{jf};
        fprintf('\n===== [%d/%d] %s, spec %s (%s) =====\n', k, nRuns, name, ...
            tag, datestr(now, 'HH:MM:SS'));
        [ok, minutes, msg] = runOne(name, useCovidDummy, useCISS);
        summary(k, :) = {name, tag, ok, minutes, msg};
        close all
    end
end

fprintf('\n===== Summary (%.1f minutes in total) =====\n', toc(tAll) / 60);
for k = 1:nRuns
    if summary{k, 3}, status = 'OK  '; else, status = 'FAIL'; end
    fprintf('%s  %-24s %-8s %6.1f min  %s\n', status, summary{k, 1}, ...
        summary{k, 2}, summary{k, 4}, summary{k, 5});
end
fprintf('%d of %d runs failed.\n', sum(~[summary{:, 3}]), nRuns);
diary off

%% Local functions
function [ok, minutes, msg] = runOne(name, useCovidDummy, useCISS)
% Runs one script in this function's own workspace with the given spec.
setappdata(0, 'GaR_useCovidDummy', useCovidDummy);
setappdata(0, 'GaR_useCISS', useCISS);
% The scripts start with 'clear', which empties this workspace, so keep the
% name and start time in appdata too.
setappdata(0, 'GaR_runName', name);
setappdata(0, 'GaR_runStart', now);
try
    run([name, '.m']);
    ok = true;
    msg = '';
catch err
    ok = false;
    msg = err.message;
    fprintf(2, '%s failed:\n%s\n', getappdata(0, 'GaR_runName'), ...
        getReport(err, 'extended'));
end
minutes = (now - getappdata(0, 'GaR_runStart')) * 24 * 60;
resetSpec();
end

function resetSpec()
% Remove the overrides so scripts run on their own use their defaults again.
if isappdata(0, 'GaR_useCovidDummy'), rmappdata(0, 'GaR_useCovidDummy'); end
if isappdata(0, 'GaR_useCISS'),       rmappdata(0, 'GaR_useCISS');       end
if isappdata(0, 'GaR_runName'),       rmappdata(0, 'GaR_runName');       end
if isappdata(0, 'GaR_runStart'),      rmappdata(0, 'GaR_runStart');      end
end

function tag = specName(useCovidDummy, useCISS)
tag = '';
if ~useCovidDummy, tag = [tag, '_noDUM']; end
if useCISS,        tag = [tag, '_CISS'];  end
if isempty(tag),   tag = 'main';          end
end
