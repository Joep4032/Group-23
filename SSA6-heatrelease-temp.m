%% Run this to quickly generate the plots in SSA 6 - Heatrelease MATLAB - Joep

clear; clc;

addpath('Functions', 'Nasa');

global Runiv
Runiv = 8.314;
[SpS, ~] = myload(fullfile('Nasa', 'NasaThermalDatabase.mat'), ...
    {'Diesel', 'O2', 'N2', 'CO2', 'H2O'});

load(fullfile('ExperimentResults', '20261202_131649', 'ExperimentResults.mat'), ...
    'ExperimentResults');

eo     = ExperimentResults.Options;
ExpCyl = ExperimentResults.Geometry;
fuels  = ExperimentResults.Fuels;

runs = faRunsFromCbl23(fullfile('Data', 'cbl23_csv'), eo.AirFlowFit_gs);

ModelValidation = faValidateModel(ExperimentResults, runs, ExpCyl, fuels, SpS(2:5), eo);

figDir = 'ModelValidationPlots';
faExportFigures(ExperimentResults, ModelValidation, figDir);
winopen(fullfile(figDir, 'AllLoads'));