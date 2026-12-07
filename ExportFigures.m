%% Export figures as vector PDFs (ADDED 02/12)
% Reloads the saved results of RunExperimentAnalysis (no re-analysis) and
% writes light-mode vector PDFs to <results folder>/Figures/:
%   AllLoads/  every plot with all loads overlaid, one axes per file
%   PerLoad/   the same quantities with the loads side by side
% The tabbed figures of RunExperimentAnalysis are for looking around;
% these files are for the report.

%% User path
% TODO (generalise later): every user sets the path to their own Group-23
% clone here. Leave the line of a colleague commented out, add your own.

%repoRoot = 'C:\Users\cs\OneDrive - TU Eindhoven\Uni\Year 2\Quartile 2\4CBLB10 - Sustainable Fuels - Plan A or B\Group-23';   % Csanad
repoRoot = 'C:\DATA\Summary-notes\Year 2\Q2 summary\CBL Sustainable fuels A or B\MATLAB code\Example Data Set'; % Joep

if ~isfolder(repoRoot)
    error('ExportFigures:path', ['repoRoot does not exist on this computer. ', ...
        'Set it at the top of ExportFigures.m to your Group-23 folder.']);
end
addpath(fullfile(repoRoot, 'Functions'));

%% Which results: '' = newest folder in ExperimentResults
resultsFolder = '';

if isempty(resultsFolder)
    d = dir(fullfile(repoRoot, 'ExperimentResults'));
    d = d([d.isdir] & ~startsWith({d.name}, '.'));
    if isempty(d)
        error('ExportFigures:noResults', 'No results yet: run RunExperimentAnalysis first.');
    end
    [~, newest] = max([d.datenum]);
    resultsFolder = fullfile(d(newest).folder, d(newest).name);
end
figureFolder = fullfile(resultsFolder, 'Figures');
if ~isfolder(figureFolder), mkdir(figureFolder); end

%% Draw and export (CHANGED 02/12: standalone figures, see faExportFigures)
r = load(fullfile(resultsFolder, 'ExperimentResults.mat'));
validationFile = fullfile(resultsFolder, 'ModelValidation.mat');
if isfile(validationFile)
    v = load(validationFile);
    faExportFigures(r.ExperimentResults, v.ModelValidation, figureFolder);
else
    faExportFigures(r.ExperimentResults, [], figureFolder);
end

fprintf('\nFigures saved in:\n%s\n', figureFolder);
if ~exist('openFolder', 'var') || openFolder   % set openFolder = false to skip
    winopen(figureFolder);
end
