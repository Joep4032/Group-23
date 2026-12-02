function fig = faPlotExperiment(results)
%FAPLOTEXPERIMENT Tabbed window comparing measured runs.
% ADDED 25/11 for the experimental-results analysis.
% CHANGED 02/12 (layout): one panel per load; colour family = load
% (faLoadColours: blues, oranges, greens), shade = SOI (light = late,
% dark = early); line style = fuel when more than one fuel is plotted.
% Last panel of each row overlays all loads (the full sweep) in the same
% colours, so loads and timings can be compared directly. Pressure is zoomed on the
% combustion. SOI trends: one colour per load, now incl. ignition delay
% and pressure indicators (ISCO2 dropped: for one fuel it is ISFC times a
% constant).

KPI = results.KPI;
curves = results.Curves;
nRun = numel(curves);

% Panels: one per target load (all runs in one panel if no load given)
loadOf = KPI.TargetIMEP_bar;
loads = unique(loadOf(isfinite(loadOf)))';
if isempty(loads)
    loads = NaN;
    loadOf(:) = NaN;
end
nLoad = numel(loads);
panelOf = zeros(nRun, 1);
for i = 1:nRun
    if isnan(loads(1))
        panelOf(i) = 1;
    else
        panelOf(i) = find(loads == loadOf(i), 1);
    end
end

% Colour family by load, shade by SOI, line style by fuel
soi = KPI.SOI_bTDC_deg;
soiRange = [min(soi) max(soi)];
if diff(soiRange) == 0
    soiRange = soiRange + [-0.5 0.5];
end
colourOf = @(k) faLoadColours(panelOf(k), (soi(k) - soiRange(1))/diff(soiRange));

fuels = unique(KPI.Fuel, 'stable');
styles = {'-', '--', ':', '-.'};
styleOf = @(f) styles{1 + mod(find(fuels == f, 1) - 1, numel(styles))};

fig = figure( ...
    'Name', 'Experimental results', ...
    'NumberTitle', 'off', ...
    'Color', 'w', ...
    'Position', [100 60 1250 750]);

tabs = uitabgroup(fig);

%% Curve tabs: one panel per load
plotCurves(tabs, 'Pressure', 1, ...
    @(c) deal(c.CA, c.PressureFiltered_Pa/1e5), [-30 60], ...
    'Crank angle [deg aTDC]', 'Pressure [bar]', 'Cylinder pressure');

plotCurves(tabs, 'pV diagrams', 1, ...
    @(c) deal(c.Volume_m3*1000, c.PressureFiltered_Pa/1e5), [], ...
    'Volume [L]', 'Pressure [bar]', 'pV diagram (log-log)', true);

plotCurves(tabs, 'Heat release', 2, ...
    {@(c) deal(c.CA, c.aROHR_Jdeg), @(c) deal(c.CAwindow, c.Qnorm)}, ...
    {[-20 60], [-20 80]}, 'Crank angle [deg aTDC]', ...
    {'aROHR [J/deg]', 'Cumulative heat [-]'}, ...
    {'Apparent rate of heat release', 'Normalised cumulative heat'});

plotCurves(tabs, 'Gamma and temperature', 2, ...
    {@(c) deal(c.CA, c.Gamma), @(c) deal(c.CA, c.Temperature_K)}, ...
    {[-180 180], [-180 180]}, 'Crank angle [deg aTDC]', ...
    {'\gamma [-]', 'Temperature [K]'}, ...
    {'Heat capacity ratio', 'Mean gas temperature'});

%% SOI trends: one line per load (and fuel)

tab = uitab(tabs, 'Title', 'SOI trends');
tl = tiledlayout(tab, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

fields = {'CA50_deg', 'IgnitionDelay_ms', 'PeakPressure_bar', ...
          'MaxPressureRise_bar_deg', 'IndicatedEfficiency_pct', ...
          'ISFC_gkWh', 'ISNOx_gkWh', 'COV_IMEP_pct'};
labels = {'CA50 [deg aTDC]', 'Ignition delay [ms]', 'Peak pressure [bar]', ...
          'Max. pressure rise [bar/deg]', 'Indicated efficiency [%]', ...
          'ISFC [g/kWh]', 'ISNO_x [g/kWh]', 'COV of IMEP [%]'};

handles = gobjects(0);
names = {};
for iPlot = 1:numel(fields)
    ax = nexttile(tl);
    hold(ax, 'on');
    for g = 1:nLoad
        for f = 1:numel(fuels)
            rows = KPI(panelOf == g & KPI.Fuel == fuels(f), :);
            if isempty(rows), continue, end
            rows = sortrows(rows, 'SOI_bTDC_deg');
            h = plot(ax, rows.SOI_bTDC_deg, rows.(fields{iPlot}), ...
                [styles{1 + mod(f-1, numel(styles))} 'o'], ...
                'Color', faLoadColours(g), 'MarkerFaceColor', faLoadColours(g), ...
                'MarkerSize', 4, 'LineWidth', 1.4);
            if iPlot == 1
                handles(end+1) = h; %#ok<AGROW>
                names{end+1} = groupName(loads(g), fuels(f), numel(fuels)); %#ok<AGROW>
            end
        end
    end
    xlabel(ax, 'SOI [deg bTDC]');
    ylabel(ax, labels{iPlot});
    grid(ax, 'on');
    box(ax, 'on');
end
lg = legend(handles, names, 'Interpreter', 'none', 'Orientation', 'horizontal');
lg.Layout.Tile = 'north';

%% KPI table

tab = uitab(tabs, 'Title', 'KPI table');

tableData = table2cell(KPI);
for col = 1:width(KPI)
    if isstring(KPI{:,col})
        tableData(:,col) = cellstr(KPI{:,col});
    end
end

uitable( ...
    'Parent', tab, ...
    'Units', 'normalized', ...
    'Position', [0.01 0.06 0.98 0.93], ...
    'Data', tableData, ...
    'ColumnName', KPI.Properties.VariableNames, ...
    'RowName', []);

uicontrol( ...
    'Parent', tab, ...
    'Style', 'text', ...
    'Units', 'normalized', ...
    'Position', [0.01 0.005 0.98 0.045], ...
    'BackgroundColor', 'w', ...
    'HorizontalAlignment', 'left', ...
    'String', ['IS = indicated specific (pV work); BS = brake specific ', ...
    '(needs brake power). NaN = input missing or excluded. ', ...
    'CO2 = combustion CO2 (carbon balance), not lifecycle CO2.']);

%% Nested helper: one panel per load, colour = SOI
    function plotCurves(tabGroup, tabTitle, nRows, getXY, xLimits, ...
            xLabel, yLabels, rowTitles, logScale)
        if nargin < 9, logScale = false; end
        if ~iscell(getXY), getXY = {getXY}; end
        if ~iscell(xLimits), xLimits = {xLimits}; end
        if ~iscell(yLabels), yLabels = {yLabels}; end
        if ~iscell(rowTitles), rowTitles = {rowTitles}; end

        t = uitab(tabGroup, 'Title', tabTitle);
        nPanel = nLoad + (nLoad > 1);   % extra overlay panel if > 1 load
        layout = tiledlayout(t, nRows, nPanel, 'TileSpacing', 'compact', ...
            'Padding', 'compact');
        axList = gobjects(nRows, nPanel);
        for r = 1:nRows
            for p = 1:nPanel
                a = nexttile(layout);
                hold(a, 'on');
                isOverlay = p > nLoad;
                if isOverlay
                    ks = 1:nRun;
                else
                    ks = find(panelOf == p)';
                end
                [~, order] = sort(soi(ks));
                ks = ks(order);
                hRun = gobjects(numel(ks), 1);
                for q = 1:numel(ks)
                    k = ks(q);
                    [x, y] = getXY{r}(curves(k));
                    hRun(q) = plot(a, x, y, styleOf(KPI.Fuel(k)), ...
                        'Color', colourOf(k), 'LineWidth', 1.4);
                end
                % Top row: SOI legend per load, load legend on the overlay
                if r == 1 && isOverlay
                    hL = gobjects(nLoad, 1);
                    for g = 1:nLoad
                        hL(g) = plot(a, NaN, NaN, '-', 'LineWidth', 2.5, ...
                            'Color', faLoadColours(g));
                    end
                    legend(a, hL, arrayfun(@(L) sprintf('%.1f bar', L), ...
                        loads, 'UniformOutput', false), ...
                        'Location', 'northeast', 'FontSize', 7);
                elseif r == 1 && ~isempty(ks)
                    if numel(fuels) > 1
                        names = arrayfun(@(k) sprintf('%s, SOI %g', ...
                            KPI.Fuel(k), soi(k)), ks, 'UniformOutput', false);
                    else
                        names = arrayfun(@(k) sprintf('SOI %g', soi(k)), ...
                            ks, 'UniformOutput', false);
                    end
                    legend(a, hRun, names, 'Location', 'northeast', ...
                        'FontSize', 7, 'NumColumns', 2);
                end
                if ~isempty(xLimits{r}), xlim(a, xLimits{r}); end
                if logScale, set(a, 'XScale', 'log', 'YScale', 'log'); end
                grid(a, 'on');
                box(a, 'on');
                xlabel(a, xLabel);
                if p == 1, ylabel(a, yLabels{r}); end
                if isOverlay
                    title(a, sprintf('%s, all loads', rowTitles{r}));
                elseif isnan(loads(p))
                    title(a, rowTitles{r});
                else
                    title(a, sprintf('%s, %.1f bar', rowTitles{r}, loads(p)));
                end
                axList(r, p) = a;
            end
            linkaxes(axList(r, :), 'y');
        end
    end
end

%% Local functions

function s = groupName(load, fuel, nFuels)
if isnan(load)
    s = char(fuel);
elseif nFuels > 1
    s = sprintf('%s, %.1f bar', fuel, load);
else
    s = sprintf('%.1f bar', load);
end
end
