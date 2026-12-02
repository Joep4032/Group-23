function fig = faPlotValidation(v)
%FAPLOTVALIDATION Plots for faValidateModel.
% ADDED 25/11 (model validation / timing prediction).
%   Tab 1: calibration run, measured vs calibrated model
%   Tab 2: predicted KPIs vs SOI, measured points overlaid
%   Tab 3: tables (calibration, prediction, validation)

models = v.Models;
nModel = numel(models);

fig = figure( ...
    'Name', 'Model validation and timing prediction', ...
    'NumberTitle', 'off', ...
    'Color', 'w', ...
    'Position', [120 40 1250 780]);

tabs = uitabgroup(fig);

if nModel == 0
    tab = uitab(tabs, 'Title', 'No calibration');
    uicontrol('Parent', tab, 'Style', 'text', 'Units', 'normalized', ...
        'Position', [0.05 0.45 0.9 0.1], 'BackgroundColor', 'w', ...
        'String', 'No run could be used for calibration (see warnings).');
    return
end

% CHANGED 02/12 (layout): one colour per load (faLoadColours, same
% families as faPlotExperiment), model always dashed red against the black
% measurement, short titles, and a third column with the pressure
% difference (measured - model) to show where they disagree.
K = v.MeasuredKPI;
groupLoad = NaN(nModel, 1);
groupSOI = NaN(nModel, 1);
groupFuel = repmat({''}, nModel, 1);
for i = 1:nModel
    jCal = find(strcmp(arrayfun(@(k) char(k.RunID), K, 'UniformOutput', false), ...
        models{i}.CalibrationRunID), 1);
    if ~isempty(jCal)
        groupLoad(i) = K(jCal).TargetIMEP_bar;
        groupSOI(i) = K(jCal).SOI_bTDC_deg;
        groupFuel{i} = char(K(jCal).Fuel);
    end
end
% Load index per model, so 1.5 bar is blue here as in faPlotExperiment
allLoads = unique([K.TargetIMEP_bar]);
allLoads = allLoads(isfinite(allLoads));
colors = zeros(nModel, 3);
for i = 1:nModel
    iLoad = find(allLoads == groupLoad(i), 1);
    if isempty(iLoad), iLoad = i; end
    colors(i,:) = faLoadColours(iLoad);
end
modelColour = [0.85 0.15 0.10];
shortName = @(i) shortLabel(groupFuel{i}, groupLoad(i), groupSOI(i), models{i}.Label);

%% Tab 1: calibration, measured vs model

tab = uitab(tabs, 'Title', 'Calibration');
tl = tiledlayout(tab, nModel, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:nModel
    mm = models{i};
    c = mm.Measured;
    s = mm.ModelCycle;

    ax1 = nexttile(tl);
    hold(ax1, 'on');
    plot(ax1, c.CA, c.PressureFiltered_Pa/1e5, 'k', 'LineWidth', 1.5);
    plot(ax1, s.Theta_degATDC, s.Pressure_Pa/1e5, '--', ...
        'Color', modelColour, 'LineWidth', 1.5);
    xlim(ax1, [-30 60]);
    ylabel(ax1, 'Pressure [bar]');
    title(ax1, ['Pressure, ' shortName(i)], 'Interpreter', 'none');
    grid(ax1, 'on'); box(ax1, 'on');

    ax2 = nexttile(tl);
    hold(ax2, 'on');
    plot(ax2, c.CA, c.aROHR_Jdeg, 'k', 'LineWidth', 1.2);
    plot(ax2, s.Theta_degATDC, s.HeatRelease_Jdeg, '--', ...
        'Color', modelColour, 'LineWidth', 1.5);
    xlim(ax2, [-20 60]);
    ylabel(ax2, 'aROHR [J/deg]');
    title(ax2, ['Heat release, ' shortName(i)], 'Interpreter', 'none');
    grid(ax2, 'on'); box(ax2, 'on');

    % Disagreement: measured minus model pressure on the measured grid
    ax3 = nexttile(tl);
    inWindow = c.CA >= -30 & c.CA <= 60;
    pModel = interp1(s.Theta_degATDC, s.Pressure_Pa/1e5, c.CA(inWindow));
    dp = c.PressureFiltered_Pa(inWindow)/1e5 - pModel;
    plot(ax3, c.CA(inWindow), dp, 'Color', colors(i,:), 'LineWidth', 1.4);
    yline(ax3, 0, 'k:');
    xlim(ax3, [-30 60]);
    ylabel(ax3, '\Deltap [bar]');
    title(ax3, sprintf('Measured - model (RMS %.1f bar)', ...
        sqrt(mean(dp.^2, 'omitnan'))));
    grid(ax3, 'on'); box(ax3, 'on');

    if i == nModel
        for axi = [ax1 ax2 ax3]
            xlabel(axi, 'Crank angle [deg aTDC]');
        end
    end
end
lg = legend(ax1, {'Measured', 'Calibrated model'}, 'Orientation', 'horizontal');
lg.Layout.Tile = 'north';

%% Tab 2: timing prediction with measured points

tab = uitab(tabs, 'Title', 'Timing prediction');
tl = tiledlayout(tab, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

predFields = {'GrossEff_pct', 'GrossISFC_gkWh', 'CA50_deg', ...
              'PeakPressure_bar', 'MaxPressureRise_bar_deg', 'FuelMass_mg'};
labels = {'Gross indicated efficiency [%]', 'Gross ISFC [g/kWh]', ...
          'CA50 [deg aTDC]', 'Peak pressure [bar]', ...
          'Max. pressure rise [bar/deg]', 'Fuel mass [mg/cycle]'};

measuredValue = @(k, field) measuredFor(k, field, v);
legendHandles = gobjects(0);
legendItems = {};

for iPlot = 1:numel(predFields)
    ax = nexttile(tl);
    hold(ax, 'on');

    for i = 1:nModel
        mm = models{i};
        P = mm.Prediction;
        [soi, order] = sort([P.SOI_bTDC_deg]);
        y = [P.(predFields{iPlot})];
        y = y(order);

        h = plot(ax, soi, y, '-', 'Color', colors(i,:), 'LineWidth', 1.5);

        best = find([P(order).IsBest], 1);
        if ~isempty(best)
            plot(ax, soi(best), y(best), 'p', 'MarkerSize', 12, ...
                'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor', 'k');
        end

        for j = mm.MeasuredRuns(:)'
            yj = measuredValue(K(j), predFields{iPlot});
            if isfinite(yj)
                if strcmp(char(K(j).RunID), mm.CalibrationRunID)
                    marker = 's';
                else
                    marker = 'o';
                end
                plot(ax, K(j).SOI_bTDC_deg, yj, marker, 'MarkerSize', 6, ...
                    'MarkerEdgeColor', 'k', 'MarkerFaceColor', colors(i,:));
            end
        end

        if iPlot == 1
            legendHandles(end+1) = h; %#ok<AGROW>
            legendItems{end+1} = shortName(i); %#ok<AGROW>
        end
    end

    xlabel(ax, 'SOI [deg bTDC]');
    ylabel(ax, labels{iPlot});
    grid(ax, 'on'); box(ax, 'on');
end

lg = legend(legendHandles, legendItems, 'Orientation', 'horizontal', ...
    'Interpreter', 'none');
lg.Layout.Tile = 'north';
title(tl, ['Line = model, square = calibration run, circles = other ', ...
    'measured timings, star = best predicted timing'], 'FontSize', 9);

%% Tab 3: tables

tab = uitab(tabs, 'Title', 'Tables');
addTable(tab, v.Calibration, [0.01 0.70 0.98 0.27], 'Calibration and validation at the calibration timing');
addTable(tab, v.Prediction, [0.01 0.36 0.98 0.30], 'Predicted timings');
addTable(tab, v.Validation, [0.01 0.02 0.98 0.30], 'Prediction vs other measured timings');
end

%% Local functions

function s = shortLabel(fuel, load, soi, fallback)
if isfinite(load)
    s = sprintf('%s, %.1f bar (cal. SOI %g)', fuel, load, soi);
else
    s = fallback;
end
end

function y = measuredFor(k, field, v)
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

function addTable(parent, T, position, heading)
uicontrol('Parent', parent, 'Style', 'text', 'Units', 'normalized', ...
    'Position', [position(1) position(2)+position(4) position(3) 0.025], ...
    'BackgroundColor', 'w', 'HorizontalAlignment', 'left', ...
    'FontWeight', 'bold', 'String', heading);

if isempty(T) || width(T) == 0
    data = {'(none yet: measure more timings of the same fuel and load)'};
    names = {''};
else
    data = table2cell(T);
    names = T.Properties.VariableNames;
end

uitable('Parent', parent, 'Units', 'normalized', 'Position', position, ...
    'Data', data, 'ColumnName', names, 'RowName', []);
end
