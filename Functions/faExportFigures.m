function faExportFigures(results, validation, outDir)
%FAEXPORTFIGURES Standalone light-mode vector PDFs for reports.
% ADDED 02/12. Every plot is its own figure with a fixed paper size, so it
% stays legible on its own (no tabs, no squeezed panels):
%   <outDir>/AllLoads/  one axes, all loads overlaid (colour family = load,
%                       shade = SOI, see faLoadColours)
%   <outDir>/PerLoad/   the loads side by side (one panel per load)
% Prefix Exp_ = measured data, Val_Cal_ = calibrated model vs its
% calibration run, Val_Pred_ = predicted timings vs the other measured runs.
%
%   faExportFigures(ExperimentResults, ModelValidation, folder)
%   faExportFigures(ExperimentResults, [], folder)   (no validation plots)

if nargin < 2, validation = []; end

allDir = fullfile(outDir, 'AllLoads');
perDir = fullfile(outDir, 'PerLoad');
for d = {allDir, perDir}
    if ~isfolder(d{1}), mkdir(d{1}); end
    delete(fullfile(d{1}, '*.pdf'));    % generated files only
end

KPI = results.KPI;
curves = results.Curves;
nRun = numel(curves);

% Load index per run (colour family) and SOI shade
loads = unique(KPI.TargetIMEP_bar(isfinite(KPI.TargetIMEP_bar)))';
if isempty(loads), loads = NaN; end
nLoad = numel(loads);
loadIdx = ones(nRun, 1);
for k = 1:nRun
    g = find(loads == KPI.TargetIMEP_bar(k), 1);
    if ~isempty(g), loadIdx(k) = g; end
end
soi = KPI.SOI_bTDC_deg;
soiRange = [min(soi) max(soi)];
if diff(soiRange) == 0, soiRange = soiRange + [-0.5 0.5]; end
shade = @(s) (s - soiRange(1))/diff(soiRange);
colourOf = @(g, s) faLoadColours(g, shade(s));
loadNames = arrayfun(@loadName, loads, 'UniformOutput', false);
shadeNote = sprintf('light = SOI %g, dark = SOI %g', soiRange);

Q = quantities();

%% Measured data

for q = 1:numel(Q)
    % All loads in one axes
    [fig, ax] = singleAxes(16, 11);
    [~, order] = sort(soi);
    for k = order(:)'
        [x, y] = Q(q).meas(curves(k));
        plot(ax, x, y, 'Color', colourOf(loadIdx(k), soi(k)), 'LineWidth', 1.1);
    end
    finishAxes(ax, Q(q));
    title(ax, [Q(q).title ', all loads']);
    lg = legend(ax, dummyLines(ax, nLoad), loadNames, 'Location', Q(q).loc);
    lg.Title.String = shadeNote;
    lg.Title.FontWeight = 'normal';
    lg.Title.FontSize = 7;
    saveFig(fig, allDir, ['Exp_' Q(q).file]);

    % Loads side by side
    [fig, axs] = rowAxes(nLoad);
    for g = 1:nLoad
        ks = find(loadIdx == g);
        [~, o2] = sort(soi(ks));
        ks = ks(o2);
        h = gobjects(numel(ks), 1);
        for n = 1:numel(ks)
            [x, y] = Q(q).meas(curves(ks(n)));
            h(n) = plot(axs(g), x, y, 'Color', colourOf(g, soi(ks(n))), ...
                'LineWidth', 1.1);
        end
        finishAxes(axs(g), Q(q), g > 1);
        title(axs(g), loadNames{g});
    end
    linkaxes(axs, 'y');
    sharedSoiLegend(axs(end), unique(soi)', shade);
    saveFig(fig, perDir, ['Exp_' Q(q).file]);
end

% SOI trends of the KPIs, one file each
T = trendFields();
fuels = unique(KPI.Fuel, 'stable');
styles = {'-', '--', ':', '-.'};
for t = 1:size(T, 1)
    [fig, ax] = singleAxes(14, 10);
    h = gobjects(0);
    names = {};
    for g = 1:nLoad
        for f = 1:numel(fuels)
            rows = sortrows(KPI(loadIdx == g & KPI.Fuel == fuels(f), :), ...
                'SOI_bTDC_deg');
            if isempty(rows), continue, end
            h(end+1) = plot(ax, rows.SOI_bTDC_deg, rows.(T{t,1}), ...
                [styles{1 + mod(f-1, 4)} 'o'], 'Color', faLoadColours(g), ...
                'MarkerFaceColor', faLoadColours(g), 'MarkerSize', 5, ...
                'LineWidth', 1.4); %#ok<AGROW>
            if numel(fuels) > 1
                names{end+1} = sprintf('%s, %s', fuels(f), loadNames{g}); %#ok<AGROW>
            else
                names{end+1} = loadNames{g}; %#ok<AGROW>
            end
        end
    end
    xlabel(ax, 'SOI [deg bTDC]');
    ylabel(ax, T{t,2});
    title(ax, sprintf('%s vs injection timing', T{t,3}));
    legend(ax, h, names, 'Location', 'best');
    saveFig(fig, allDir, ['Exp_Trend_' T{t,4}]);
end

%% Model validation

if isempty(validation), return, end
models = validation.Models;
nModel = numel(models);
runIDs = cellstr(string(KPI.RunID));

calIdx = zeros(nModel, 1);
gOf = ones(nModel, 1);
for i = 1:nModel
    calIdx(i) = find(strcmp(runIDs, models{i}.CalibrationRunID), 1);
    gOf(i) = loadIdx(calIdx(i));
end
calName = @(i) sprintf('%s (cal. SOI %g)', loadNames{gOf(i)}, soi(calIdx(i)));
measCol = @(i) faLoadColours(gOf(i), 0.45);
modelCol = @(i) faLoadColours(gOf(i), 1);
ink = [0.15 0.15 0.15];

% Calibration: measured vs model, every quantity
for q = 1:numel(Q)
    [fig, ax] = singleAxes(16, 11);
    for i = 1:nModel
        [x, y] = Q(q).meas(models{i}.Measured);
        plot(ax, x, y, '-', 'Color', measCol(i), 'LineWidth', 1.4);
        [x, y] = Q(q).model(models{i}.ModelCycle);
        plot(ax, x, y, '--', 'Color', modelCol(i), 'LineWidth', 1.4);
    end
    finishAxes(ax, Q(q));
    title(ax, [Q(q).title ': measured vs calibrated model']);
    hL = gobjects(nModel + 2, 1);
    for i = 1:nModel
        hL(i) = plot(ax, NaN, NaN, '-', 'Color', faLoadColours(gOf(i)), 'LineWidth', 2.5);
    end
    hL(nModel+1) = plot(ax, NaN, NaN, '-', 'Color', ink, 'LineWidth', 1.4);
    hL(nModel+2) = plot(ax, NaN, NaN, '--', 'Color', ink, 'LineWidth', 1.4);
    legend(ax, hL, [arrayfun(calName, 1:nModel, 'UniformOutput', false), ...
        {'Measured', 'Model'}], 'Location', Q(q).loc, 'FontSize', 7);
    saveFig(fig, allDir, ['Val_Cal_' Q(q).file]);

    [fig, axs] = rowAxes(nModel);
    for i = 1:nModel
        [x, y] = Q(q).meas(models{i}.Measured);
        h1 = plot(axs(i), x, y, '-', 'Color', measCol(i), 'LineWidth', 1.4);
        [x, y] = Q(q).model(models{i}.ModelCycle);
        h2 = plot(axs(i), x, y, '--', 'Color', modelCol(i), 'LineWidth', 1.4);
        finishAxes(axs(i), Q(q), i > 1);
        title(axs(i), calName(i));
        legend(axs(i), [h1 h2], {'Measured', 'Model'}, 'Location', Q(q).loc, ...
            'FontSize', 6);
    end
    linkaxes(axs, 'y');
    saveFig(fig, perDir, ['Val_Cal_' Q(q).file]);
end

% Calibration: pressure difference, all loads
[fig, ax] = singleAxes(16, 11);
h = gobjects(nModel, 1);
names = cell(nModel, 1);
for i = 1:nModel
    [ca, dp] = pressureDiff(models{i}.Measured, models{i}.ModelCycle);
    h(i) = plot(ax, ca, dp, 'Color', faLoadColours(gOf(i)), 'LineWidth', 1.4);
    names{i} = sprintf('%s, RMS %.2f bar', calName(i), rms(dp, 'omitnan'));
end
yline(ax, 0, ':', 'Color', ink);
xlim(ax, [-30 60]);
xlabel(ax, 'Crank angle [deg aTDC]');
ylabel(ax, '\Deltap = p_{meas} - p_{model} [bar]');
title(ax, 'Pressure difference, measured - calibrated model');
legend(ax, h, names, 'Location', 'southeast');
saveFig(fig, allDir, 'Val_Cal_PressureDifference');

% Prediction at the other measured timings (needs the stored cycles)
hasCycles = isfield(models{1}, 'PredictionCycles');
if ~hasCycles
    warning('faExportFigures:noCycles', ['ModelValidation has no predicted ', ...
        'cycles (made before 02/12): rerun RunExperimentAnalysis for the ', ...
        'Val_Pred_ curve plots.']);
end

if hasCycles
    % Pressure, measured vs predicted, at the first, calibration and last SOI
    [fig, axs] = rowAxes(nModel);
    for i = 1:nModel
        mm = models{i};
        js = mm.MeasuredRuns(:)';
        sj = soi(js);
        pick = unique([min(sj), soi(calIdx(i)), max(sj)]);
        h = gobjects(0); names = {};
        for s = pick
            j = js(find(sj == s, 1));
            [x, y] = Q(1).meas(curves(j));
            h(end+1) = plot(axs(i), x, y, '-', 'Color', colourOf(gOf(i), s), ...
                'LineWidth', 1.4); %#ok<AGROW>
            [x, y] = Q(1).model(mm.PredictionCycles{mm.PredictionSOI == s});
            h(end+1) = plot(axs(i), x, y, '--', 'Color', colourOf(gOf(i), s), ...
                'LineWidth', 1.4); %#ok<AGROW>
            names = [names, {sprintf('SOI %g measured', s), ...
                sprintf('SOI %g model', s)}]; %#ok<AGROW>
        end
        finishAxes(axs(i), Q(1), i > 1);
        title(axs(i), calName(i));
    end
    linkaxes(axs, 'y');
    sharedSoiLegend(axs(end), pick, shade, true);
    saveFig(fig, perDir, 'Val_Pred_Pressure');

    % Pressure difference at every measured SOI
    [fig, axs] = rowAxes(nModel);
    rmsTable = cell(nModel, 1);
    for i = 1:nModel
        mm = models{i};
        js = mm.MeasuredRuns(:)';
        [~, o2] = sort(soi(js));
        js = js(o2);
        h = gobjects(numel(js), 1);
        r = NaN(numel(js), 2);
        for n = 1:numel(js)
            s = soi(js(n));
            [ca, dp] = pressureDiff(curves(js(n)), ...
                mm.PredictionCycles{mm.PredictionSOI == s});
            h(n) = plot(axs(i), ca, dp, 'Color', colourOf(gOf(i), s), 'LineWidth', 1.1);
            r(n,:) = [s, rms(dp, 'omitnan')];
        end
        rmsTable{i} = r;
        yline(axs(i), 0, ':', 'Color', ink);
        xlim(axs(i), [-30 60]);
        grid(axs(i), 'on'); box(axs(i), 'on');
        xlabel(axs(i), 'Crank angle [deg aTDC]');
        if i == 1, ylabel(axs(i), '\Deltap = p_{meas} - p_{model} [bar]'); end
        title(axs(i), calName(i));
    end
    linkaxes(axs, 'y');
    sharedSoiLegend(axs(end), unique(soi)', shade);
    saveFig(fig, perDir, 'Val_Pred_PressureDifference');

    % RMS of that difference vs SOI, all loads
    [fig, ax] = singleAxes(14, 10);
    h = gobjects(nModel, 1);
    for i = 1:nModel
        r = rmsTable{i};
        h(i) = plot(ax, r(:,1), r(:,2), '-o', 'Color', faLoadColours(gOf(i)), ...
            'MarkerFaceColor', faLoadColours(gOf(i)), 'MarkerSize', 5, 'LineWidth', 1.4);
        plot(ax, soi(calIdx(i)), r(r(:,1) == soi(calIdx(i)), 2), 's', ...
            'MarkerSize', 9, 'MarkerEdgeColor', ink, 'LineWidth', 1.2);
    end
    xlabel(ax, 'SOI [deg bTDC]');
    ylabel(ax, 'RMS of p_{meas} - p_{model}, -30 to 60 deg [bar]');
    title(ax, 'Pressure prediction error vs injection timing');
    hc = plot(ax, NaN, NaN, 's', 'MarkerSize', 9, 'MarkerEdgeColor', ink, 'LineWidth', 1.2);
    legend(ax, [h; hc], [arrayfun(calName, 1:nModel, 'UniformOutput', false), ...
        {'Calibration run'}], 'Location', 'best');
    saveFig(fig, allDir, 'Val_Pred_PressureRMS');
end

% Predicted KPIs vs SOI with the measured points
P = predictionFields();
for t = 1:size(P, 1)
    [fig, ax] = singleAxes(14, 10.5);
    h = gobjects(nModel, 1);
    for i = 1:nModel
        mm = models{i};
        col = faLoadColours(gOf(i));
        pr = mm.Prediction;
        [sp, o2] = sort([pr.SOI_bTDC_deg]);
        y = [pr.(P{t,1})];
        y = y(o2);
        h(i) = plot(ax, sp, y, '-', 'Color', col, 'LineWidth', 1.5);
        best = find([pr(o2).IsBest], 1);
        if ~isempty(best)
            plot(ax, sp(best), y(best), 'p', 'MarkerSize', 12, ...
                'MarkerFaceColor', col, 'MarkerEdgeColor', ink);
        end
        for j = mm.MeasuredRuns(:)'
            yj = measuredFor(validation.MeasuredKPI(j), P{t,1}, validation);
            if ~isfinite(yj), continue, end
            mk = 'o';
            if j == calIdx(i), mk = 's'; end
            plot(ax, soi(j), yj, mk, 'MarkerSize', 6, 'MarkerEdgeColor', ink, ...
                'MarkerFaceColor', col);
        end
    end
    hk = [plot(ax, NaN, NaN, '-', 'Color', ink, 'LineWidth', 1.5), ...
          plot(ax, NaN, NaN, 's', 'MarkerEdgeColor', ink, 'MarkerFaceColor', 'w'), ...
          plot(ax, NaN, NaN, 'o', 'MarkerEdgeColor', ink, 'MarkerFaceColor', 'w'), ...
          plot(ax, NaN, NaN, 'p', 'MarkerSize', 10, 'MarkerEdgeColor', ink, 'MarkerFaceColor', 'w')];
    xlabel(ax, 'SOI [deg bTDC]');
    ylabel(ax, P{t,2});
    title(ax, sprintf('%s: predicted vs measured', P{t,3}));
    legend(ax, [h; hk(:)], [arrayfun(calName, 1:nModel, 'UniformOutput', false), ...
        {'Model prediction', 'Calibration run', 'Other measured runs', ...
        'Best predicted timing'}], 'Location', 'bestoutside', 'FontSize', 7);
    saveFig(fig, allDir, ['Val_Pred_' P{t,4}]);
end

% Prediction errors vs SOI (validation table)
V = validation.Validation;
E = {'CA50_error_deg',          'CA50 error, model - measured [deg]',          'CA50Error';
     'PeakPressure_error_pct',  'Peak pressure error, model - measured [%]',   'PeakPressureError';
     'GrossEff_error_pctpt',    'Gross efficiency error, model - measured [%-pt]', 'EfficiencyError'};
if height(V) > 0
    for t = 1:size(E, 1)
        [fig, ax] = singleAxes(14, 10);
        h = gobjects(0); names = {};
        for i = 1:nModel
            rows = V(strcmp(cellstr(string(V.CalibrationRunID)), ...
                models{i}.CalibrationRunID), :);
            rows = sortrows(rows, 'SOI_bTDC_deg');
            if all(~isfinite(rows.(E{t,1}))), continue, end
            h(end+1) = plot(ax, rows.SOI_bTDC_deg, rows.(E{t,1}), '-o', ...
                'Color', faLoadColours(gOf(i)), 'MarkerFaceColor', ...
                faLoadColours(gOf(i)), 'MarkerSize', 5, 'LineWidth', 1.4); %#ok<AGROW>
            names{end+1} = calName(i); %#ok<AGROW>
        end
        yline(ax, 0, ':', 'Color', ink);
        xlabel(ax, 'SOI [deg bTDC]');
        ylabel(ax, E{t,2});
        title(ax, 'Prediction error at the measured timings');
        if ~isempty(h), legend(ax, h, names, 'Location', 'best'); end
        saveFig(fig, allDir, ['Val_Pred_' E{t,3}]);
    end
end
end

%% Local functions

function Q = quantities()
% Curve quantities: measured getter, model getter, axes settings.
Q = struct( ...
    'file',  {'Pressure', 'pV', 'HeatRelease', 'CumulativeHeat', 'Gamma', 'Temperature'}, ...
    'title', {'Cylinder pressure', 'pV diagram', 'Rate of heat release', ...
              'Cumulative heat release', 'Heat capacity ratio', 'Mean gas temperature'}, ...
    'meas',  {@(c) deal(c.CA, c.PressureFiltered_Pa/1e5), ...
              @(c) deal(c.Volume_m3*1000, c.PressureFiltered_Pa/1e5), ...
              @(c) deal(c.CA, c.aROHR_Jdeg), ...
              @(c) deal(c.CAwindow, c.Qnorm), ...
              @(c) deal(c.CA, c.Gamma), ...
              @(c) deal(c.CA, c.Temperature_K)}, ...
    'model', {@(s) deal(s.Theta_degATDC, s.Pressure_Pa/1e5), ...
              @(s) deal(s.Volume_m3*1000, s.Pressure_Pa/1e5), ...
              @(s) deal(s.Theta_degATDC, s.HeatRelease_Jdeg), ...
              @(s) deal(s.Theta_degATDC, s.BurnFraction), ...
              @(s) deal(s.Theta_degATDC, s.Gamma), ...
              @(s) deal(s.Theta_degATDC, s.Temperature_K)}, ...
    'xlim',  {[-30 60], [], [-20 60], [-20 80], [-180 180], [-180 180]}, ...
    'xlabel', {'Crank angle [deg aTDC]', 'Volume [L]', 'Crank angle [deg aTDC]', ...
               'Crank angle [deg aTDC]', 'Crank angle [deg aTDC]', 'Crank angle [deg aTDC]'}, ...
    'ylabel', {'Pressure [bar]', 'Pressure [bar]', 'aROHR [J/deg]', ...
               'Normalised cumulative heat [-]', '\gamma [-]', 'Temperature [K]'}, ...
    'log',   {false, true, false, false, false, false}, ...
    'loc',   {'northwest', 'northeast', 'northeast', 'southeast', 'southwest', 'northwest'});
end

function T = trendFields()
T = {'CA50_deg',                'CA50 [deg aTDC]',               'CA50',                    'CA50';
     'IgnitionDelay_ms',        'Ignition delay [ms]',           'Ignition delay',          'IgnitionDelay';
     'PeakPressure_bar',        'Peak pressure [bar]',           'Peak pressure',           'PeakPressure';
     'MaxPressureRise_bar_deg', 'Max. pressure rise [bar/deg]',  'Max. pressure rise rate', 'PressureRise';
     'IndicatedEfficiency_pct', 'Indicated efficiency [%]',      'Indicated efficiency',    'Efficiency';
     'ISFC_gkWh',               'ISFC [g/kWh]',                  'ISFC',                    'ISFC';
     'ISNOx_gkWh',              'ISNO_x [g/kWh]',                'Specific NO_x',           'ISNOx';
     'COV_IMEP_pct',            'COV of IMEP [%]',               'Cycle-to-cycle variation','COV';
     'BurnDuration10to90_deg',  'Burn duration CA10-CA90 [deg]', 'Burn duration',           'BurnDuration';
     'ISCO2_gkWh',              'ISCO_2 [g/kWh]',                'Specific CO_2',           'ISCO2';
     'ISCO_gkWh',               'ISCO [g/kWh]',                  'Specific CO',             'ISCO';
     'ISHC_gkWh',               'ISHC [g/kWh]',                  'Specific HC',             'ISHC'};
end

function P = predictionFields()
P = {'GrossEff_pct',            'Gross indicated efficiency [%]', 'Gross efficiency',  'Efficiency';
     'GrossISFC_gkWh',          'Gross ISFC [g/kWh]',             'Gross ISFC',        'ISFC';
     'CA50_deg',                'CA50 [deg aTDC]',                'CA50',              'CA50';
     'PeakPressure_bar',        'Peak pressure [bar]',            'Peak pressure',     'PeakPressure';
     'MaxPressureRise_bar_deg', 'Max. pressure rise [bar/deg]',   'Max. pressure rise rate', 'PressureRise';
     'FuelMass_mg',             'Fuel mass [mg/cycle]',           'Fuel mass',         'FuelMass'};
end

function [fig, ax] = singleAxes(w, h)
fig = newFig(w, h);
ax = axes(fig);
hold(ax, 'on');
end

function [fig, axs] = rowAxes(n)
% n panels side by side at the report text width (16 cm), so the PDF is
% included at its natural size and the 7 pt text stays legible.
fig = newFig(16, 7.5);
set(fig, 'DefaultAxesFontSize', 7, 'DefaultLegendFontSize', 6);
tl = tiledlayout(fig, 1, n, 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(1, n);
for i = 1:n
    axs(i) = nexttile(tl);
    hold(axs(i), 'on');
end
end

function fig = newFig(w, h)
fig = figure('Visible', 'off', 'Units', 'centimeters', ...
    'Position', [1 1 w h], 'Color', 'w');
set(fig, 'DefaultAxesFontSize', 9, 'DefaultLegendFontSize', 8, ...
    'DefaultAxesTitleFontWeight', 'bold', 'DefaultAxesTitleFontSizeMultiplier', 1.05);
end

function finishAxes(ax, q, hideYLabel)
if nargin < 3, hideYLabel = false; end
if ~isempty(q.xlim), xlim(ax, q.xlim); end
if q.log, set(ax, 'XScale', 'log', 'YScale', 'log'); end
xlabel(ax, q.xlabel);
if ~hideYLabel, ylabel(ax, q.ylabel); end
grid(ax, 'on');
box(ax, 'on');
end

function h = dummyLines(ax, n)
h = gobjects(n, 1);
for g = 1:n
    h(g) = plot(ax, NaN, NaN, '-', 'Color', faLoadColours(g), 'LineWidth', 2.5);
end
end

function sharedSoiLegend(ax, soiList, shade, withStyles)
% One legend under a row of panels: grey shades stand for the SOI (the
% same light-to-dark shading is used in every load colour).
if nargin < 4, withStyles = false; end
h = gobjects(0);
names = {};
for s = soiList
    h(end+1) = plot(ax, NaN, NaN, '-', 'LineWidth', 1.6, ...
        'Color', faLoadColours(5, shade(s))); %#ok<AGROW>
    names{end+1} = sprintf('SOI %g', s); %#ok<AGROW>
end
if withStyles
    h(end+1) = plot(ax, NaN, NaN, '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.4);
    h(end+1) = plot(ax, NaN, NaN, '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.4);
    names = [names, {'Measured', 'Model'}];
end
lg = legend(ax, h, names, 'Orientation', 'horizontal', 'FontSize', 6);
lg.ItemTokenSize = [12 6];   % short line samples so the row fits 16 cm
lg.Layout.Tile = 'south';
end

function [ca, dp] = pressureDiff(c, s)
win = c.CA >= -30 & c.CA <= 60;
ca = c.CA(win);
dp = c.PressureFiltered_Pa(win)/1e5 - interp1(s.Theta_degATDC, s.Pressure_Pa/1e5, ca);
end

function s = loadName(L)
if isnan(L), s = 'all runs'; else, s = sprintf('%.1f bar', L); end
end

function saveFig(fig, folder, name)
% Light mode whatever the MATLAB theme, then vector PDF.
ink = [0.15 0.15 0.15];
if isprop(fig, 'Theme'), fig.Theme = 'light'; end
for ax = findobj(fig, 'Type', 'axes')'
    set(ax, 'Color', 'w', 'XColor', ink, 'YColor', ink, 'GridColor', ink, ...
        'GridAlpha', 0.15, 'MinorGridColor', ink, 'XGrid', 'on', ...
        'YGrid', 'on', 'Box', 'on');   % every plot gets a grid
    ax.Title.Color = ink;
end
set(findobj(fig, 'Type', 'legend'), 'Color', 'w', 'TextColor', ink, ...
    'EdgeColor', [0.6 0.6 0.6]);
for lg = findobj(fig, 'Type', 'legend')'
    lg.Title.Color = ink;
end
exportgraphics(fig, fullfile(folder, [name '.pdf']), 'ContentType', 'vector', ...
    'BackgroundColor', 'white');
close(fig);
end

function y = measuredFor(k, field, v)
% Measured value matching a predicted KPI (same as faPlotValidation).
Vd = v.Vd_m3;
switch field
    case 'GrossEff_pct'
        mf = k.FuelFlow_gs/1000/(k.RPM/120);
        y = 100*k.GrossIMEP_bar*1e5*Vd/(mf*lhvOf(k, v));
    case 'GrossISFC_gkWh'
        mf = k.FuelFlow_gs/1000/(k.RPM/120);
        y = mf/(k.GrossIMEP_bar*1e5*Vd)*3.6e9;
    case 'CA50_deg'
        y = k.CA50_deg;
    case 'PeakPressure_bar'
        y = k.PeakPressure_bar;
    case 'MaxPressureRise_bar_deg'
        y = k.MaxPressureRise_bar_deg;
    case 'FuelMass_mg'
        y = k.FuelFlow_gs/(k.RPM/120)*1000;
    otherwise
        y = NaN;
end
end

function L = lhvOf(k, v)
idx = find(strcmp({v.Fuels.Name}, char(k.Fuel)), 1);
L = NaN;
if ~isempty(idx)
    L = v.Fuels(idx).LHV_Jkg;
end
end
