function sweep = run_squeeze_sweep_glyd_vs_oring(squeezeRatios, overrides)
    %RUN_SQUEEZE_SWEEP_GLYD_VS_ORING Cross sweep over squeeze ratio x seal type.
    %
    % For every squeeze ratio in squeezeRatios, runs both a single-material O-ring
    % and a glyd-ring under identical pressure / temperature, and reports how the
    % service life depends on installation squeeze for each configuration.
    %
    % Expected outcome: the glyd-ring should be markedly less sensitive to
    % squeeze tolerance because the PTFE slipper carries most of the sealing
    % function while the NBR ring only supplies preload.
    %
    % Example:
    %   sweep = run_squeeze_sweep_glyd_vs_oring([0.04 0.06 0.08 0.10 0.12], ...
    %       struct('tmaxDays', 20, 'nMax', 180));

    if nargin < 1 || isempty(squeezeRatios)
        squeezeRatios = [0.04 0.06 0.08 0.10 0.12];
    end
    if nargin < 2 || isempty(overrides)
        overrides = struct();
    end

    base = overrides;
    base.useContactPenalty = get_option(base, 'useContactPenalty', true);
    base.plotEvery    = get_option(base, 'plotEvery',    inf);
    base.saveEvery    = get_option(base, 'saveEvery',    inf);
    base.verboseEvery = get_option(base, 'verboseEvery', inf);
    base.useParpool   = get_option(base, 'useParpool',   false);
    base.cleanResults = get_option(base, 'cleanResults', true);
    base.saveRoot     = get_option(base, 'saveRoot',     './Results_SqueezeGlydVsORing');

    Q_allow = get_option(base, 'Q_allow', 1e-12);
    h_ptfe  = get_option(base, 'h_ptfe',  1.5e-3);
    nCases  = numel(squeezeRatios);

    oring_cases = repmat(struct('squeeze', [], 'tvec', [], 'results', []), nCases, 1);
    glyd_cases  = oring_cases;

    for k = 1:nCases
        s = squeezeRatios(k);
        fprintf('\n=== Squeeze %.1f%% : O-ring ===\n', s*100);
        oringOpts = base;
        oringOpts.useGlydRing = false;
        oringOpts.squeeze_ratio = s;
        oringOpts.nameSuffix = "oring_sq" + sanitize(s);
        [~, tO, rO] = main_seal(1, oringOpts);
        oring_cases(k).squeeze = s; oring_cases(k).tvec = tO; oring_cases(k).results = rO;

        fprintf('\n=== Squeeze %.1f%% : Glyd-ring ===\n', s*100);
        glydOpts = base;
        glydOpts.useGlydRing = true;
        glydOpts.h_ptfe = h_ptfe;
        glydOpts.squeeze_ratio = s;
        glydOpts.nameSuffix = "glyd_sq" + sanitize(s);
        [~, tG, rG] = main_seal(1, glydOpts);
        glyd_cases(k).squeeze = s; glyd_cases(k).tvec = tG; glyd_cases(k).results = rG;
    end

    sweep.squeezeRatios = squeezeRatios;
    sweep.Q_allow       = Q_allow;
    sweep.h_ptfe        = h_ptfe;
    sweep.oring         = oring_cases;
    sweep.glyd          = glyd_cases;
    sweep.summary       = summarize(oring_cases, glyd_cases, Q_allow);

    fig = plot_sweep(oring_cases, glyd_cases, Q_allow, h_ptfe);
    outDir = fullfile(string(base.saveRoot), "figures");
    if ~exist(outDir, 'dir'); mkdir(outDir); end
    outFile = fullfile(outDir, "squeeze_glyd_vs_oring.png");
    exportgraphics(fig, outFile, 'Resolution', 300);
    sweep.figure = outFile;

    summaryFile = fullfile(string(base.saveRoot), "squeeze_glyd_vs_oring_summary.csv");
    writetable(sweep.summary, summaryFile);
    sweep.summaryFile = summaryFile;

    disp(sweep.summary);
    fprintf('Saved figure : %s\n', outFile);
    fprintf('Saved summary: %s\n', summaryFile);
end

function summary = summarize(oring_cases, glyd_cases, Q_allow)
    nCases = numel(oring_cases);
    SqueezePct = zeros(2*nCases, 1);
    SealType   = strings(2*nCases, 1);
    LeakTime_days = nan(2*nCases, 1);
    FinalQp = zeros(2*nCases, 1);
    FinalTopPc_MPa = zeros(2*nCases, 1);
    FinalDfMax = zeros(2*nCases, 1);

    for k = 1:nCases
        for which = 1:2
            row = (k-1)*2 + which;
            if which == 1
                c = oring_cases(k); SealType(row) = "O-ring";
            else
                c = glyd_cases(k);  SealType(row) = "Glyd-ring";
            end
            SqueezePct(row) = c.squeeze * 100;
            q = safe_series(c.results, 'leakage_Q_poiseuille', size(c.tvec));
            idx = find(q >= Q_allow, 1, 'first');
            if ~isempty(idx); LeakTime_days(row) = c.tvec(idx)/86400; end
            FinalQp(row)         = q(end);
            FinalTopPc_MPa(row)  = safe_last(c.results, 'contact_top_mean') / 1e6;
            FinalDfMax(row)      = c.results.Df_max(end);
        end
    end
    summary = table(SqueezePct, SealType, LeakTime_days, FinalQp, FinalTopPc_MPa, FinalDfMax);
end

function fig = plot_sweep(oring_cases, glyd_cases, Q_allow, h_ptfe)
    fig = figure('Color', 'w', 'Position', [80 80 1200 820]);
    sq = arrayfun(@(c)c.squeeze, oring_cases(:)) * 100;
    leakO = arrayfun(@(c)safe_leak_time(c, Q_allow), oring_cases(:));
    leakG = arrayfun(@(c)safe_leak_time(c, Q_allow), glyd_cases(:));
    QpO   = arrayfun(@(c)safe_last(c.results, 'leakage_Q_poiseuille'), oring_cases(:));
    QpG   = arrayfun(@(c)safe_last(c.results, 'leakage_Q_poiseuille'), glyd_cases(:));
    PcO   = arrayfun(@(c)safe_last(c.results, 'contact_top_mean'), oring_cases(:)) / 1e6;
    PcG   = arrayfun(@(c)safe_last(c.results, 'contact_top_mean'), glyd_cases(:)) / 1e6;
    DfO   = arrayfun(@(c)c.results.Df_max(end), oring_cases(:));
    DfG   = arrayfun(@(c)c.results.Df_max(end), glyd_cases(:));

    subplot(2,2,1)
    plot(sq, leakO, 'ko-', 'LineWidth', 1.5); hold on
    plot(sq, leakG, 'rs-', 'LineWidth', 1.6);
    xlabel('Squeeze ratio [%]'); ylabel('Poiseuille leak time [days]');
    title('Service Life vs Squeeze'); grid on
    legend('O-ring', sprintf('Glyd-ring (h_{PTFE}=%.1f mm)', h_ptfe*1e3), 'Location', 'best');

    subplot(2,2,2)
    semilogy(sq, max(QpO, realmin), 'ko-', 'LineWidth', 1.5); hold on
    semilogy(sq, max(QpG, realmin), 'rs-', 'LineWidth', 1.6);
    yline(Q_allow, 'b--', 'Q_{allow}', 'LineWidth', 1.0);
    xlabel('Squeeze ratio [%]'); ylabel('Final Q_P [m^3/s]');
    title('Final Leakage Rate'); grid on

    subplot(2,2,3)
    plot(sq, PcO, 'ko-', 'LineWidth', 1.5); hold on
    plot(sq, PcG, 'rs-', 'LineWidth', 1.6);
    xlabel('Squeeze ratio [%]'); ylabel('Top mean p_c [MPa]');
    title('Mating-surface Contact Pressure'); grid on

    subplot(2,2,4)
    plot(sq, DfO, 'ko-', 'LineWidth', 1.5); hold on
    plot(sq, DfG, 'rs-', 'LineWidth', 1.6);
    xlabel('Squeeze ratio [%]'); ylabel('Final D_f max [-]');
    title('Fatigue Damage'); grid on

    sgtitle('Squeeze-ratio Sensitivity: O-ring vs Glyd-ring')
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

function tag = sanitize(x)
    tag = regexprep(sprintf('%.3f', x), '\.', 'p');
end

function value = get_option(s, name, defaultValue)
    if isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = defaultValue;
    end
end
