function comparison = run_glyd_vs_oring(overrides)
    %RUN_GLYD_VS_ORING Baseline contrast: single-material O-ring vs glyd-ring
    %composite seal (PTFE slipper + NBR storage ring) under identical service
    %conditions. Reports leakage life and degradation evolution side-by-side.
    %
    % Example:
    %   comparison = run_glyd_vs_oring();
    %   comparison = run_glyd_vs_oring(struct('tmaxDays', 30, 'nMax', 200));

    if nargin < 1 || isempty(overrides)
        overrides = struct();
    end

    base = overrides;
    base.plotEvery    = get_option(base, 'plotEvery',    inf);
    base.saveEvery    = get_option(base, 'saveEvery',    inf);
    base.verboseEvery = get_option(base, 'verboseEvery', inf);
    base.useParpool   = get_option(base, 'useParpool',   false);
    base.cleanResults = get_option(base, 'cleanResults', true);
    base.saveRoot     = get_option(base, 'saveRoot',     './Results_GlydVsORing');

    oring = base;
    oring.useGlydRing = false;
    oring.nameSuffix  = "ORing";

    glyd = base;
    glyd.useGlydRing = true;
    glyd.h_ptfe      = get_option(base, 'h_ptfe', 1.5e-3);
    glyd.nameSuffix  = "Glyd";

    fprintf('\n=== Baseline: single-material O-ring (NBR) ===\n');
    [physicsORing, tORing, resultsORing] = main_seal(1, oring);

    fprintf('\n=== Composite: glyd-ring (PTFE slipper + NBR) ===\n');
    [physicsGlyd, tGlyd, resultsGlyd] = main_seal(1, glyd);

    comparison.oring.physics = physicsORing;
    comparison.oring.tvec    = tORing;
    comparison.oring.results = resultsORing;
    comparison.glyd.physics  = physicsGlyd;
    comparison.glyd.tvec     = tGlyd;
    comparison.glyd.results  = resultsGlyd;

    comparison.summary = summarize_pair(tORing, resultsORing, tGlyd, resultsGlyd, glyd.h_ptfe);

    fig = plot_glyd_vs_oring(tORing, resultsORing, tGlyd, resultsGlyd);
    outDir = fullfile(string(base.saveRoot), "figures");
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end
    outFile = fullfile(outDir, "glyd_vs_oring.png");
    exportgraphics(fig, outFile, 'Resolution', 300);
    comparison.figure = outFile;

    summaryFile = fullfile(string(base.saveRoot), "glyd_vs_oring_summary.csv");
    writetable(comparison.summary, summaryFile);

    disp(comparison.summary);
    fprintf('Saved comparison figure: %s\n', outFile);
    fprintf('Saved summary CSV:       %s\n', summaryFile);
end

function summary = summarize_pair(tA, rA, tB, rB, h_ptfe)
    summary = table;
    summary.Case = ["O-ring (NBR only)"; sprintf("Glyd-ring (PTFE %.2f mm + NBR)", h_ptfe*1e3)];
    summary.FinalTime_days       = [tA(end); tB(end)] / 86400;
    summary.FinalDfMax           = [rA.Df_max(end);    rB.Df_max(end)];
    summary.FinalAlphaMax        = [rA.alpha_max(end); rB.alpha_max(end)];
    summary.FinalCLAvg           = [rA.CL_avg(end);    rB.CL_avg(end)];
    summary.FinalLFrac_mm        = [rA.LFrac(end);     rB.LFrac(end)] * 1e3;
    summary.FinalLeakage_Q_m3s   = [safe_last(rA, 'leakage_Q'); safe_last(rB, 'leakage_Q')];
    summary.FinalPoiseuille_Q    = [safe_last(rA, 'leakage_Q_poiseuille'); ...
                                    safe_last(rB, 'leakage_Q_poiseuille')];
    summary.DarcyLeakTime_days       = [safe_last(rA, 'leakage_time_darcy'); ...
                                        safe_last(rB, 'leakage_time_darcy')];
    summary.PoiseuilleLeakTime_days  = [safe_last(rA, 'leakage_time_poiseuille'); ...
                                        safe_last(rB, 'leakage_time_poiseuille')];
    summary.LeakagePath              = [logical(safe_last(rA, 'leakage_connected')); ...
                                        logical(safe_last(rB, 'leakage_connected'))];
    summary.FinalTopPc_MPa           = [safe_last(rA, 'contact_top_mean'); ...
                                        safe_last(rB, 'contact_top_mean')] / 1e6;
end

function fig = plot_glyd_vs_oring(tA, rA, tB, rB)
    fig = figure('Color', 'w', 'Position', [80 80 1200 800]);
    tdA = tA / 86400;
    tdB = tB / 86400;

    subplot(2,3,1)
    plot(tdA, rA.Df_max, 'k--', 'LineWidth', 1.4); hold on
    plot(tdB, rB.Df_max, 'r-',  'LineWidth', 1.6);
    xlabel('Time [days]'); ylabel('D_f max [-]');
    title('Fatigue Damage'); grid on
    legend('O-ring (NBR)','Glyd-ring','Location','best')

    subplot(2,3,2)
    plot(tdA, rA.alpha_max, 'k--', 'LineWidth', 1.4); hold on
    plot(tdB, rB.alpha_max, 'r-',  'LineWidth', 1.6);
    xlabel('Time [days]'); ylabel('\alpha_{age} max [-]');
    title('Thermal-Oxidative Aging'); grid on

    subplot(2,3,3)
    plot(tdA, rA.CL_avg, 'k--', 'LineWidth', 1.4); hold on
    plot(tdB, rB.CL_avg, 'r-',  'LineWidth', 1.6);
    xlabel('Time [days]'); ylabel('Avg C_L [-]');
    title('Fluid Uptake'); grid on

    subplot(2,3,4)
    plot(tdA, rA.LFrac*1e3, 'k--', 'LineWidth', 1.4); hold on
    plot(tdB, rB.LFrac*1e3, 'r-',  'LineWidth', 1.6);
    xlabel('Time [days]'); ylabel('Damage front [mm]');
    title('Phase-field Damage Front'); grid on

    subplot(2,3,5)
    semilogy(tdA, max(safe_series(rA, 'leakage_Q'),            realmin), 'k--', 'LineWidth', 1.4); hold on
    semilogy(tdB, max(safe_series(rB, 'leakage_Q'),            realmin), 'r-',  'LineWidth', 1.6);
    semilogy(tdA, max(safe_series(rA, 'leakage_Q_poiseuille'), realmin), 'k:',  'LineWidth', 1.2);
    semilogy(tdB, max(safe_series(rB, 'leakage_Q_poiseuille'), realmin), 'r:',  'LineWidth', 1.4);
    if isfield(rA, 'Q_allow')
        yline(rA.Q_allow, 'b-', 'Q_{allow}', 'LineWidth', 1.0);
    end
    xlabel('Time [days]'); ylabel('Q [m^3/s]');
    title('Leakage Rate'); grid on
    legend('Q_D O-ring','Q_D Glyd','Q_P O-ring','Q_P Glyd','Location','best')

    subplot(2,3,6)
    plot(tdA, safe_series(rA, 'contact_top_mean')/1e6, 'k--', 'LineWidth', 1.4); hold on
    plot(tdB, safe_series(rB, 'contact_top_mean')/1e6, 'r-',  'LineWidth', 1.6);
    xlabel('Time [days]'); ylabel('Top mean p_c [MPa]');
    title('Mating-surface Contact Pressure'); grid on

    sgtitle('O-ring vs Glyd-ring — Service-life comparison')
end

function y = safe_series(results, fieldName)
    if isfield(results, fieldName)
        y = results.(fieldName);
    else
        firstField = fieldnames(results);
        y = zeros(size(results.(firstField{1})));
    end
end

function y = safe_last(results, fieldName)
    s = safe_series(results, fieldName);
    if isempty(s)
        y = NaN;
    else
        y = s(end);
    end
end

function value = get_option(s, name, defaultValue)
    if isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = defaultValue;
    end
end
