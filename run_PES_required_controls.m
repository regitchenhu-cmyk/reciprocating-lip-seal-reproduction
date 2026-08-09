function controls = run_PES_required_controls(whichControl)
%RUN_PES_REQUIRED_CONTROLS Additional controls requested before PES submission.
%
% These runs are intentionally separated from the reported manuscript sweeps.
% They address reviewer-facing gaps:
%   C1_to_failure       - extend the standard glyd-ring until true crossing
%   fixed_hnbr_sweep    - vary PTFE thickness while holding NBR thickness fixed
%   long_aging_probe    - run a long-time case to test whether bulk aging activates
%   pressure_barrier_control - put PTFE on the high-pressure transport side
%   constitutive_sensitivity - compare linearized and neo-Hookean mechanics
%   mesh_convergence    - compare C1 leakage outputs on three mesh levels
%   timestep_sensitivity - compare C1 leakage outputs for three initial steps
%   parameter_sensitivity - vary three uncertain parameters by +/-50 percent
%   diffusion_benchmark - compare FluidDiffusion with a finite-slab solution
%
% Example:
%   run_PES_required_controls("C1_to_failure")
%   run_PES_required_controls("fixed_hnbr_sweep")
%   run_PES_required_controls("long_aging_probe")

if nargin < 1 || isempty(whichControl)
    whichControl = "all";
end
whichControl = string(whichControl);

controls = struct();

if whichControl == "all" || whichControl == "C1_to_failure"
    controls.C1_to_failure = run_c1_to_failure();
end

if whichControl == "all" || whichControl == "fixed_hnbr_sweep"
    controls.fixed_hnbr_sweep = run_fixed_hnbr_sweep();
end

if whichControl == "all" || whichControl == "long_aging_probe"
    controls.long_aging_probe = run_long_aging_probe();
end

if whichControl == "all" || whichControl == "pressure_barrier_control"
    controls.pressure_barrier_control = run_pressure_barrier_control();
end

if whichControl == "all" || whichControl == "constitutive_sensitivity"
    controls.constitutive_sensitivity = run_constitutive_sensitivity();
end

if whichControl == "all" || whichControl == "mesh_convergence"
    controls.mesh_convergence = run_mesh_convergence();
end

if whichControl == "all" || whichControl == "timestep_sensitivity"
    controls.timestep_sensitivity = run_timestep_sensitivity();
end

if whichControl == "all" || whichControl == "parameter_sensitivity"
    controls.parameter_sensitivity = run_parameter_sensitivity();
end

if whichControl == "all" || whichControl == "diffusion_benchmark"
    controls.diffusion_benchmark = run_diffusion_benchmark();
end
end

function out = run_c1_to_failure()
opts = struct();
opts.useGlydRing = true;
opts.h_ptfe = 1.5e-3;
opts.P_max = 21e6;
opts.T_service = 353.15;
opts.squeeze_ratio = 0.08;
opts.Q_allow = 1e-10;
opts.mesh = struct('Nx', 24, 'Ny', 34);
opts.tmaxDays = 30;
opts.nMax = 450;
opts.saveEvery = inf;
opts.plotEvery = inf;
opts.verboseEvery = 25;
opts.cleanResults = true;
opts.saveRoot = "./Results_PES_Controls";
opts.nameSuffix = "C1_Glyd_toFailure";

[physics, tvec, results] = main_seal(1, opts);
out.physics = physics;
out.tvec = tvec;
out.results = results;
out.summary = summarize_one(tvec, results, opts.Q_allow);
end

function out = run_fixed_hnbr_sweep()
hPTFE = [0.5 1.0 1.5 2.0 2.5] * 1e-3;
hNBR = 3.5e-3;
baseLy = 5.0e-3;
baseAbsSqueeze = 0.08 * baseLy;

rows = table();
cases = cell(numel(hPTFE), 1);
for i = 1:numel(hPTFE)
    Ly = hNBR + hPTFE(i);
    opts = struct();
    opts.useGlydRing = true;
    opts.h_ptfe = hPTFE(i);
    opts.P_max = 21e6;
    opts.T_service = 393.15;
    opts.alpha_boundary = 0.1;
    opts.Q_allow = 5e-11;
    opts.squeeze_ratio = baseAbsSqueeze / Ly; % keep absolute squeeze fixed
    opts.mesh = struct('Nx', 22, 'Ny', 32, 'Ly', Ly);
    opts.tmaxDays = 8.23;
    opts.nMax = 220;
    opts.saveEvery = inf;
    opts.plotEvery = inf;
    opts.verboseEvery = 25;
    opts.cleanResults = true;
    opts.saveRoot = "./Results_PES_Controls";
    opts.nameSuffix = "fixedHNBR_hPTFE_" + sanitize_local(hPTFE(i) * 1e3) + "mm";

    [physics, tvec, results] = main_seal(1, opts);
    cases{i} = struct('physics', physics, 'tvec', tvec, 'results', results, 'opts', opts);
    row = summarize_one(tvec, results, opts.Q_allow);
    row.h_PTFE_mm = hPTFE(i) * 1e3;
    row.h_NBR_mm = hNBR * 1e3;
    row.Ly_mm = Ly * 1e3;
    row.squeeze_ratio = opts.squeeze_ratio;
    rows = [rows; row]; %#ok<AGROW>
end

out.cases = cases;
out.summary = rows;
writetable(rows, fullfile("Results_PES_Controls", "fixed_hnbr_sweep_summary.csv"));
end

function out = run_long_aging_probe()
opts = struct();
opts.useGlydRing = true;
opts.h_ptfe = 1.5e-3;
opts.P_max = 21e6;
opts.T_service = 423.15; % 150 degC
opts.alpha_boundary = 0.1;
opts.Q_allow = 5e-11;
opts.squeeze_ratio = 0.08;
opts.mesh = struct('Nx', 20, 'Ny', 28);
opts.tmaxDays = 60;
opts.nMax = 650;
opts.saveEvery = inf;
opts.plotEvery = inf;
opts.verboseEvery = 50;
opts.cleanResults = true;
opts.saveRoot = "./Results_PES_Controls";
opts.nameSuffix = "LongAgingProbe_21MPa150C";

[physics, tvec, results] = main_seal(1, opts);
out.physics = physics;
out.tvec = tvec;
out.results = results;
out.summary = summarize_one(tvec, results, opts.Q_allow);
end

function out = run_pressure_barrier_control()
opts = struct();
opts.useGlydRing = true;
opts.materialTagMode = "pressureSideBarrier";
opts.h_ptfe = 1.5e-3;
opts.P_max = 21e6;
opts.T_service = 353.15;
opts.squeeze_ratio = 0.08;
opts.Q_allow = 1e-10;
opts.mesh = struct('Nx', 24, 'Ny', 34);
opts.tmaxDays = 3;
opts.nMax = 220;
opts.saveEvery = inf;
opts.plotEvery = inf;
opts.verboseEvery = 25;
opts.cleanResults = true;
opts.saveRoot = "./Results_PES_Controls";
opts.nameSuffix = "PressureSideBarrier_C1";

[physics, tvec, results] = main_seal(1, opts);
out.physics = physics;
out.tvec = tvec;
out.results = results;
out.summary = summarize_one(tvec, results, opts.Q_allow);
end

function out = run_constitutive_sensitivity()
rows = table();
cases = [
    struct('label',"C1_linearized", 'P',21e6, 'T',353.15, 'model',"linearized")
    struct('label',"C1_neoHookean", 'P',21e6, 'T',353.15, 'model',"neoHookean")
    struct('label',"P35_linearized", 'P',35e6, 'T',353.15, 'model',"linearized")
    struct('label',"P35_neoHookean", 'P',35e6, 'T',353.15, 'model',"neoHookean")
];
caseData = cell(numel(cases), 1);
for i = 1:numel(cases)
    opts = struct();
    opts.useGlydRing = true;
    opts.h_ptfe = 1.5e-3;
    opts.P_max = cases(i).P;
    opts.T_service = cases(i).T;
    opts.squeeze_ratio = 0.08;
    opts.Q_allow = 5e-11;
    opts.constitutiveModel = cases(i).model;
    opts.mesh = struct('Nx', 20, 'Ny', 28);
    opts.tmaxDays = 0.20;
    opts.nMax = 90;
    opts.saveEvery = inf;
    opts.plotEvery = inf;
    opts.verboseEvery = 30;
    opts.cleanResults = true;
    opts.saveRoot = "./Results_PES_Controls";
    opts.nameSuffix = "Constitutive_" + cases(i).label;

    [physics, tvec, results] = main_seal(1, opts);
    caseData{i} = struct('physics', physics, 'tvec', tvec, 'results', results, 'opts', opts);
    row = summarize_one(tvec, results, opts.Q_allow);
    row.Case = cases(i).label;
    row.P_MPa = cases(i).P / 1e6;
    row.ConstitutiveModel = cases(i).model;
    row.FinalTopPcMax_MPa = safe_last_local(results, 'contact_top_max') / 1e6;
    row.FinalRightPc_MPa = safe_last_local(results, 'contact_right_mean') / 1e6;
    rows = [rows; row]; %#ok<AGROW>
end
out.cases = caseData;
out.summary = rows;
writetable(rows, fullfile("Results_PES_Controls", "constitutive_sensitivity_summary.csv"));
end

function out = run_mesh_convergence()
levels = [30 56; 40 56; 60 112];
rows = table();
caseData = cell(size(levels, 1), 1);
for i = 1:size(levels, 1)
    opts = verification_options();
    opts.mesh = struct('Nx', levels(i,1), 'Ny', levels(i,2));
    opts.initialDt = 1800;
    opts.tmaxDays = 0.14;
    opts.nMax = 10;
    opts.nameSuffix = sprintf("Mesh_%dx%d", levels(i,1), levels(i,2));

    [physics, tvec, results] = main_seal(1, opts);
    caseData{i} = struct('physics', physics, 'tvec', tvec, 'results', results, 'opts', opts);
    row = summarize_one(tvec, results, opts.Q_allow);
    row.Nx = levels(i,1);
    row.Ny = levels(i,2);
    row.ElementCount = levels(i,1) * levels(i,2);
    row.NodalDofCount = (levels(i,1) + 1) * (levels(i,2) + 1) * 6;
    rows = [rows; row]; %#ok<AGROW>
end

refQ = rows.FinalQp(end);
refT = rows.PoiseuilleLeakTime_days(end);
rows.QpRelativeError_pct = abs(rows.FinalQp - refQ) ./ max(abs(refQ), eps) * 100;
rows.LeakTimeRelativeError_pct = abs(rows.PoiseuilleLeakTime_days - refT) ./ max(abs(refT), eps) * 100;
out.cases = caseData;
out.summary = rows;
writetable(rows, fullfile("Results_PES_Controls", "mesh_convergence_summary.csv"));
end

function out = run_timestep_sensitivity()
initialDt = [75; 150; 300];
rows = table();
caseData = cell(numel(initialDt), 1);
for i = 1:numel(initialDt)
    opts = verification_options();
    opts.mesh = struct('Nx', 24, 'Ny', 34);
    opts.initialDt = initialDt(i);
    opts.nMax = 80;
    opts.nameSuffix = sprintf("TimeStep_%ds", initialDt(i));

    [physics, tvec, results] = main_seal(1, opts);
    caseData{i} = struct('physics', physics, 'tvec', tvec, 'results', results, 'opts', opts);
    row = summarize_one(tvec, results, opts.Q_allow);
    row.InitialDt_s = initialDt(i);
    row.AcceptedStepCount = numel(tvec) - 1;
    rows = [rows; row]; %#ok<AGROW>
end

refIdx = find(initialDt == min(initialDt), 1);
refQ = rows.FinalQp(refIdx);
refT = rows.PoiseuilleLeakTime_days(refIdx);
rows.QpChangeVsFinest_pct = (rows.FinalQp - refQ) ./ max(abs(refQ), eps) * 100;
rows.LeakTimeChangeVsFinest_pct = (rows.PoiseuilleLeakTime_days - refT) ./ max(abs(refT), eps) * 100;
out.cases = caseData;
out.summary = rows;
writetable(rows, fullfile("Results_PES_Controls", "timestep_sensitivity_summary.csv"));
end

function out = run_parameter_sensitivity()
cases = [
    struct('label',"baseline", 'parameter',"baseline", 'factor',1.0, 'value',NaN)
    struct('label',"DL_0p5", 'parameter',"NBR diffusivity", 'factor',0.5, 'value',3e-13)
    struct('label',"DL_1p5", 'parameter',"NBR diffusivity", 'factor',1.5, 'value',9e-13)
    struct('label',"Gc_0p5", 'parameter',"NBR fracture resistance", 'factor',0.5, 'value',100)
    struct('label',"Gc_1p5", 'parameter',"NBR fracture resistance", 'factor',1.5, 'value',300)
    struct('label',"Aperture_0p5", 'parameter',"damage aperture", 'factor',0.5, 'value',2.5e-6)
    struct('label',"Aperture_1p5", 'parameter',"damage aperture", 'factor',1.5, 'value',7.5e-6)
];
rows = table();
caseData = cell(numel(cases), 1);
for i = 1:numel(cases)
    opts = verification_options();
    opts.mesh = struct('Nx', 20, 'Ny', 28);
    opts.initialDt = 900;
    opts.nMax = 24;
    opts.nameSuffix = "Parameter_" + cases(i).label;
    switch cases(i).parameter
        case "NBR diffusivity"
            opts.DL = cases(i).value;
        case "NBR fracture resistance"
            opts.Gc = cases(i).value;
        case "damage aperture"
            opts.leakageAperturePhi = cases(i).value;
    end

    [physics, tvec, results] = main_seal(1, opts);
    caseData{i} = struct('physics', physics, 'tvec', tvec, 'results', results, 'opts', opts);
    row = summarize_one(tvec, results, opts.Q_allow);
    row.Case = cases(i).label;
    row.Parameter = cases(i).parameter;
    row.Factor = cases(i).factor;
    row.Value = cases(i).value;
    rows = [rows; row]; %#ok<AGROW>
end

baseQ = rows.FinalQp(1);
baseT = rows.PoiseuilleLeakTime_days(1);
rows.QpChange_pct = (rows.FinalQp - baseQ) ./ max(abs(baseQ), eps) * 100;
rows.LeakTimeChange_pct = (rows.PoiseuilleLeakTime_days - baseT) ./ max(abs(baseT), eps) * 100;
out.cases = caseData;
out.summary = rows;
writetable(rows, fullfile("Results_PES_Controls", "parameter_sensitivity_summary.csv"));
end

function opts = verification_options()
opts = struct();
opts.useGlydRing = true;
opts.h_ptfe = 1.5e-3;
opts.P_max = 21e6;
opts.T_service = 353.15;
opts.squeeze_ratio = 0.08;
opts.Q_allow = 5e-11;
opts.tmaxDays = 0.14;
opts.nMax = 80;
opts.initialDt = 900;
opts.saveEvery = inf;
opts.plotEvery = inf;
opts.verboseEvery = 50;
opts.cleanResults = true;
opts.useParpool = false;
opts.saveRoot = "./Results_PES_Controls";
end

function row = summarize_one(tvec, results, Q_allow)
q = safe_series_local(results, 'leakage_Q_poiseuille');
idx = find(q >= Q_allow, 1, 'first');
if isempty(idx)
    leakTime = NaN;
    censored = true;
else
    leakTime = tvec(idx) / 86400;
    censored = false;
end
row = table;
row.FinalTime_days = tvec(end) / 86400;
row.PoiseuilleLeakTime_days = leakTime;
row.Censored = censored;
row.FinalQp = q(end);
row.FinalCLAvg = safe_last_local(results, 'CL_avg');
row.FinalAlphaMax = safe_last_local(results, 'alpha_max');
row.FinalDfMax = safe_last_local(results, 'Df_max');
row.FinalTopPc_MPa = safe_last_local(results, 'contact_top_mean') / 1e6;
end

function y = safe_series_local(results, fieldName)
if isfield(results, fieldName)
    y = results.(fieldName);
else
    y = NaN;
end
end

function y = safe_last_local(results, fieldName)
s = safe_series_local(results, fieldName);
if isempty(s)
    y = NaN;
else
    y = s(end);
end
end

function tag = sanitize_local(x)
tag = regexprep(sprintf('%.3f', x), '\.', 'p');
end
