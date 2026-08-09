function sweep = run_glyd_thickness_sweep(thicknesses_mm, overrides)
    %RUN_GLYD_THICKNESS_SWEEP Sweep PTFE slipper thickness for glyd-ring composite.
    %
    % Identifies the optimal slipper thickness that maximises Poiseuille leakage life
    % at fixed pressure / temperature / squeeze. The trade-off is between (a) a thick
    % PTFE layer which blocks fluid diffusion and aging but reduces NBR storage
    % volume and (b) a thin layer which is more vulnerable to direct fluid attack.
    %
    % Example:
    %   sweep = run_glyd_thickness_sweep([0.5 1.0 1.5 2.0 2.5]*1e-3, ...
    %       struct('tmaxDays', 30, 'nMax', 220));

    if nargin < 1 || isempty(thicknesses_mm)
        thicknesses_mm = [0.5 1.0 1.5 2.0 2.5];
    end
    if nargin < 2 || isempty(overrides)
        overrides = struct();
    end
    thicknesses = thicknesses_mm(:)' * 1e-3;   % accept either mm or m through scale

    base = overrides;
    base.useGlydRing  = true;
    base.useContactPenalty = get_option(base, 'useContactPenalty', true);
    base.plotEvery    = get_option(base, 'plotEvery',    inf);
    base.saveEvery    = get_option(base, 'saveEvery',    inf);
    base.verboseEvery = get_option(base, 'verboseEvery', inf);
    base.useParpool   = get_option(base, 'useParpool',   false);
    base.cleanResults = get_option(base, 'cleanResults', true);
    base.saveRoot     = get_option(base, 'saveRoot',     './Results_GlydThicknessSweep');

    Q_allow = get_option(base, 'Q_allow', 1e-12);
    nCases  = numel(thicknesses);
    cases   = repmat(struct('h_ptfe_mm', [], 'physics', [], 'tvec', [], 'results', []), nCases, 1);

    for k = 1:nCases
        runOpts = base;
        runOpts.h_ptfe   = thicknesses(k);
        runOpts.nameSuffix = "hPTFE_" + sanitize_thickness(thicknesses(k));

        fprintf('\n=== Glyd-ring PTFE thickness %.2f mm ===\n', thicknesses(k)*1e3);
        [physics, tvec, results] = main_seal(1, runOpts);

        cases(k).h_ptfe_mm = thicknesses(k) * 1e3;
        cases(k).physics   = physics;
        cases(k).tvec      = tvec;
        cases(k).results   = results;
    end

    sweep.thicknesses_mm = thicknesses * 1e3;
    sweep.Q_allow        = Q_allow;
    sweep.cases          = cases;
    sweep.summary        = summarize_sweep(cases, Q_allow);

    fig = plot_thickness_sweep(cases, Q_allow);
    outDir = fullfile(string(base.saveRoot), "figures");
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end
    outFile = fullfile(outDir, "glyd_thickness_sweep.png");
    exportgraphics(fig, outFile, 'Resolution', 300);
    sweep.figure = outFile;

    summaryFile = fullfile(string(base.saveRoot), "glyd_thickness_summary.csv");
    writetable(sweep.summary, summaryFile);
    sweep.summaryFile = summaryFile;

    disp(sweep.summary);
    fprintf('Saved figure : %s\n', outFile);
    fprintf('Saved summary: %s\n', summaryFile);
end

function summary = summarize_sweep(cases, Q_allow)
    nCases = numel(cases);
    h_PTFE_mm                = zeros(nCases, 1);
    FinalTime_days           = zeros(nCases, 1);
    FinalDfMax               = zeros(nCases, 1);
    FinalAlphaMax            = zeros(nCases, 1);
    FinalCLAvg               = zeros(nCases, 1);
    FinalLFrac_mm            = zeros(nCases, 1);
    FinalLeakage_Q_m3s       = zeros(nCases, 1);
    FinalPoiseuille_Q_m3s    = zeros(nCases, 1);
    DarcyLeakTime_days       = nan(nCases, 1);
    PoiseuilleLeakTime_days  = nan(nCases, 1);
    LeakagePath              = false(nCases, 1);
    FinalTopPc_MPa           = zeros(nCases, 1);

    for k = 1:nCases
        t = cases(k).tvec;
        r = cases(k).results;
        q  = safe_series(r, 'leakage_Q',            size(t));
        qp = safe_series(r, 'leakage_Q_poiseuille', size(t));

        h_PTFE_mm(k)            = cases(k).h_ptfe_mm;
        FinalTime_days(k)       = t(end) / 86400;
        FinalDfMax(k)           = r.Df_max(end);
        FinalAlphaMax(k)        = r.alpha_max(end);
        FinalCLAvg(k)           = r.CL_avg(end);
        FinalLFrac_mm(k)        = r.LFrac(end) * 1e3;
        FinalLeakage_Q_m3s(k)   = q(end);
        FinalPoiseuille_Q_m3s(k)= qp(end);
        idxD = find(q  >= Q_allow, 1, 'first');
        idxP = find(qp >= Q_allow, 1, 'first');
        if ~isempty(idxD), DarcyLeakTime_days(k)      = t(idxD)/86400; end
        if ~isempty(idxP), PoiseuilleLeakTime_days(k) = t(idxP)/86400; end
        LeakagePath(k)          = logical(safe_last(r, 'leakage_connected'));
        FinalTopPc_MPa(k)       = safe_last(r, 'contact_top_mean') / 1e6;
    end

    summary = table(h_PTFE_mm, FinalTime_days, FinalDfMax, FinalAlphaMax, FinalCLAvg, ...
        FinalLFrac_mm, FinalLeakage_Q_m3s, FinalPoiseuille_Q_m3s, ...
        DarcyLeakTime_days, PoiseuilleLeakTime_days, LeakagePath, FinalTopPc_MPa);
end

function fig = plot_thickness_sweep(cases, Q_allow)
    fig = figure('Color', 'w', 'Position', [80 80 1200 820]);
    colors = parula(numel(cases));

    subplot(2,2,1); hold on
    for k = 1:numel(cases)
        t = cases(k).tvec / 86400;
        plot(t, cases(k).results.alpha_max, 'Color', colors(k,:), 'LineWidth', 1.5);
    end
    xlabel('Time [days]'); ylabel('\alpha_{age} max [-]');
    title('Aging Progression'); grid on
    legend(case_labels(cases), 'Location', 'best');

    subplot(2,2,2); hold on
    for k = 1:numel(cases)
        t = cases(k).tvec / 86400;
        plot(t, cases(k).results.CL_avg, 'Color', colors(k,:), 'LineWidth', 1.5);
    end
    xlabel('Time [days]'); ylabel('Avg C_L [-]');
    title('Fluid Uptake'); grid on

    subplot(2,2,3); hold on
    for k = 1:numel(cases)
        t = cases(k).tvec / 86400;
        r = cases(k).results;
        semilogy(t, max(safe_series(r, 'leakage_Q_poiseuille', size(t)), realmin), ...
            'Color', colors(k,:), 'LineWidth', 1.5);
    end
    yline(Q_allow, 'k--', 'Q_{allow}', 'LineWidth', 1.0);
    xlabel('Time [days]'); ylabel('Q_P [m^3/s]');
    title('Poiseuille Leakage Rate'); grid on

    subplot(2,2,4);
    h = arrayfun(@(c)c.h_ptfe_mm, cases(:));
    leakTime = arrayfun(@(c)safe_leak_time(c, Q_allow), cases(:));
    finalQp  = arrayfun(@(c)safe_last(c.results, 'leakage_Q_poiseuille'), cases(:));
    yyaxis left
    plot(h, leakTime, 'o-', 'LineWidth', 1.6);
    ylabel('Poiseuille leak time [days]');
    yyaxis right
    semilogy(h, max(finalQp, realmin), 's--', 'LineWidth', 1.4);
    ylabel('Final Q_P [m^3/s]');
    xlabel('PTFE slipper thickness h_{PTFE} [mm]');
    title('Service-life vs Slipper Thickness'); grid on

    sgtitle('Glyd-ring PTFE Thickness Sweep')
end

function out = safe_leak_time(c, Q_allow)
    q = safe_series(c.results, 'leakage_Q_poiseuille', size(c.tvec));
    idx = find(q >= Q_allow, 1, 'first');
    if isempty(idx)
        out = c.tvec(end) / 86400;
    else
        out = c.tvec(idx) / 86400;
    end
end

function labels = case_labels(cases)
    labels = strings(numel(cases), 1);
    for k = 1:numel(cases)
        labels(k) = sprintf('h_{PTFE}=%.2f mm', cases(k).h_ptfe_mm);
    end
end

function tag = sanitize_thickness(x)
    tag = regexprep(sprintf('%.3f', x*1e3), '\.', 'p') + "mm";
end

function y = safe_series(results, fieldName, targetSize)
    if isfield(results, fieldName)
        y = results.(fieldName);
    else
        y = zeros(targetSize);
    end
end

function y = safe_last(results, fieldName)
    if isfield(results, fieldName)
        s = results.(fieldName);
        if isempty(s); y = NaN; else; y = s(end); end
    else
        y = NaN;
    end
end

function value = get_option(s, name, defaultValue)
    if isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = defaultValue;
    end
end
