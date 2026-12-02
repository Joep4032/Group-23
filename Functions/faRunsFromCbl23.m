function runs = faRunsFromCbl23(folder, airFlowFit)
%FARUNSFROMCBL23 Run list for the Lab 1 data prepared in R (ADDED 02/12).
% Builds the same run structure as faReadRunList, from:
%   cbl23_matlab_inputs.csv  one row per run, written by
%                            R/Data_analysis_and_wrangling.Rmd (runs and
%                            fuel-flow readings excluded there are left
%                            out or NaN here)
%   cbl23_emissions.csv      AREX 40 readings per run (optional)
% and the Coriolis air-flow fit (polynomial in RPM, g/s), because the
% engine's own air-flow sensor is faulty.
%
% The pressure file of each run is <folder>/<run_id>.csv, written by
% R/convert_cbl23_to_csv.Rmd (crank angle, pressure in bar, injector
% current; cycles with crank-angle glitches already removed).

inputsFile = fullfile(folder, 'cbl23_matlab_inputs.csv');
assert(isfile(inputsFile), ['Not found: %s. Run the R notebooks first ', ...
    '(see R/CBL_data_pipeline_guide.docx).'], inputsFile);
T = readtable(inputsFile, 'TextType', 'char');

nRuns = height(T);
assert(nRuns > 0, 'No runs in %s.', inputsFile);

rpm = 1500;                                  % all Lab 1 runs
emis = table();
emisFile = fullfile(folder, 'cbl23_emissions.csv');
if isfile(emisFile)
    emis = readtable(emisFile, 'TextType', 'char');
else
    warning('No emissions file (%s): emission KPIs will be NaN.', emisFile);
end

runList = cell(nRuns, 1);
for i = 1:nRuns
    r = struct();
    r.RunID = T.run_id{i};
    r.Include = 1;
    r.DataFile = fullfile('cbl23_csv', [r.RunID '.csv']);  % relative to Data/
    r.Fuel = T.fuel{i};
    r.Engine = '';
    r.RPM = rpm;
    r.TargetIMEP_bar = T.load_bar(i);
    r.SOI_bTDC_deg = T.SOI_bTDC_deg(i);
    r.IntakePressure_bar = T.intake_pressure_bar(i);
    r.IntakeTemperature_K = T.intake_temperature_K(i);
    r.FuelFlow_gs = T.fuel_massflow_used_gps(i);   % NaN if excluded in R
    r.AirFlow_gs = polyval(airFlowFit, rpm);

    % AREX 40 emissions (CO in vol%, converted to ppm here)
    [r.CO2_volpct, r.CO_ppm, r.HC_ppm, r.NOx_ppm] = deal(NaN);
    if ~isempty(emis)
        j = find(strcmp(emis.run_id, r.RunID), 1);
        if ~isempty(j)
            r.CO2_volpct = emis.CO2_volpct(j);
            r.CO_ppm = emis.CO_volpct(j)*1e4;
            r.HC_ppm = emis.HC_ppm(j);
            r.NOx_ppm = emis.NOx_ppm(j);
        end
    end

    r.BrakePower_kW = NaN;                       % not measured
    r.Notes = sprintf('Lab 1, %d fuel-flow readings used', ...
        T.fuel_readings_used(i));

    runList{i} = r;
end
runs = vertcat(runList{:});   % same struct array as faReadRunList
end
