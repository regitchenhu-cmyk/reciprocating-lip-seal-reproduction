function summary = run_minimal_reproduction()
%RUN_MINIMAL_REPRODUCTION Fast solver smoke test for the public release.
%
% This test runs three coarse, short-window cases:
%   1. NBR O-ring;
%   2. horizontally partitioned PTFE-NBR glyd-ring;
%   3. pressure-side PTFE barrier.
%
% The coarse mesh and short time window verify code paths only. They do not
% reproduce the manuscript lifetime values or replace the reported sweeps.

root = fileparts(mfilename('fullpath'));
startDir = pwd;
cleanup = onCleanup(@() cd(startDir)); %#ok<NASGU>
cd(root);
addpath(genpath(root));
disable_automatic_pool();

outputRoot = fullfile(root, 'outputs', 'matlab_smoke');
if ~exist(outputRoot, 'dir')
    mkdir(outputRoot);
end

cases = [
    struct('label', "O-ring", 'name', "smoke_oring", ...
           'useGlydRing', false, 'materialTagMode', "single")
    struct('label', "Horizontal glyd-ring", 'name', "smoke_horizontal", ...
           'useGlydRing', true, 'materialTagMode', "horizontalSlipper")
    struct('label', "Pressure-side barrier", 'name', "smoke_pressure_side", ...
           'useGlydRing', true, 'materialTagMode', "pressureSideBarrier")
];

nCases = numel(cases);
caseName = strings(nCases, 1);
finalTimeDays = zeros(nCases, 1);
finalQp = zeros(nCases, 1);
finalUptake = zeros(nCases, 1);
finalAging = zeros(nCases, 1);
finalFatigue = zeros(nCases, 1);
finalTopContactMPa = zeros(nCases, 1);

for k = 1:nCases
    opts = struct();
    opts.useGlydRing = cases(k).useGlydRing;
    opts.materialTagMode = cases(k).materialTagMode;
    opts.h_ptfe = 1.5e-3;
    opts.P_max = 21e6;
    opts.T_service = 353.15;
    opts.squeeze_ratio = 0.08;
    opts.Q_allow = 1e-10;
    opts.mesh = struct('Nx', 8, 'Ny', 10);
    opts.initialDt = 60;
    opts.maxDt = 300;
    opts.nMax = 4;
    opts.tmaxDays = 0.02;
    opts.useParpool = false;
    opts.maxThreads = 4;
    opts.plotEvery = inf;
    opts.saveEvery = inf;
    opts.verboseEvery = inf;
    opts.cleanResults = true;
    opts.saveRoot = outputRoot;
    opts.sname = cases(k).name;

    fprintf('\n[%d/%d] %s\n', k, nCases, cases(k).label);
    [~, tvec, results] = main_seal(1, opts);

    caseName(k) = cases(k).label;
    finalTimeDays(k) = tvec(end) / 86400;
    finalQp(k) = safe_last(results, 'leakage_Q_poiseuille');
    finalUptake(k) = safe_last(results, 'CL_avg');
    finalAging(k) = safe_last(results, 'alpha_max');
    finalFatigue(k) = safe_last(results, 'Df_max');
    finalTopContactMPa(k) = safe_last(results, 'contact_top_mean') / 1e6;
end

summary = table(caseName, finalTimeDays, finalQp, finalUptake, ...
    finalAging, finalFatigue, finalTopContactMPa, ...
    'VariableNames', {'Case', 'FinalTime_days', 'FinalQp_m3s', ...
    'WholeSectionUptake', 'AgingMax', 'FatigueMax', 'TopContact_MPa'});

assert(all(isfinite(summary.FinalQp_m3s)), ...
    'Smoke test failed: non-finite Poiseuille leakage output.');
assert(all(summary.FinalQp_m3s >= 0), ...
    'Smoke test failed: negative Poiseuille leakage output.');
assert(all(isfinite(summary.TopContact_MPa)), ...
    'Smoke test failed: non-finite contact-pressure output.');

outFile = fullfile(outputRoot, 'minimal_reproduction_summary.csv');
writetable(summary, outFile);
fprintf('\nMinimal solver smoke test PASSED.\n');
fprintf('Summary: %s\n', outFile);
disp(summary);
end

function disable_automatic_pool()
% Keep the public smoke test lightweight and runnable without a worker pool.
try
    poolSettings = parallel.Settings;
    poolSettings.Pool.AutoCreate = false;
catch
    % Parallel Computing Toolbox is optional; parfor then uses the client.
end
end

function value = safe_last(results, fieldName)
if ~isfield(results, fieldName) || isempty(results.(fieldName))
    value = NaN;
else
    series = results.(fieldName);
    value = series(end);
end
end
