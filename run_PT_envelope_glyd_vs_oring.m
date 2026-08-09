function envelope = run_PT_envelope_glyd_vs_oring(P_list_MPa, T_list_C, overrides)
    %RUN_PT_ENVELOPE_GLYD_VS_ORING Service-envelope life heatmap.
    %
    % Sweeps service pressure (P_list_MPa, default {21,28,35}) and service
    % temperature (T_list_C, default {80,120,150}) for both single-material
    % O-ring and glyd-ring, producing two Poiseuille leak-time heatmaps and a
    % ratio heatmap (glyd-life / oring-life).
    %
    % Example:
    %   env = run_PT_envelope_glyd_vs_oring([21 28 35], [80 120 150], ...
    %       struct('tmaxDays', 25, 'nMax', 200));

    if nargin < 1 || isempty(P_list_MPa)
        P_list_MPa = [21 28 35];
    end
    if nargin < 2 || isempty(T_list_C)
        T_list_C = [80 120 150];
    end
    if nargin < 3 || isempty(overrides)
        overrides = struct();
    end

    base = overrides;
    base.useContactPenalty = get_option(base, 'useContactPenalty', true);
    base.plotEvery    = get_option(base, 'plotEvery',    inf);
    base.saveEvery    = get_option(base, 'saveEvery',    inf);
    base.verboseEvery = get_option(base, 'verboseEvery', inf);
    base.useParpool   = get_option(base, 'useParpool',   false);
    base.cleanResults = get_option(base, 'cleanResults', true);
    base.saveRoot     = get_option(base, 'saveRoot',     './Results_PTEnvelope');

    Q_allow = get_option(base, 'Q_allow', 1e-12);
    nP = numel(P_list_MPa);
    nT = numel(T_list_C);

    leakOring = nan(nT, nP);
    leakGlyd  = nan(nT, nP);
    QpOringFinal = nan(nT, nP);
    QpGlydFinal  = nan(nT, nP);
    DfOringFinal = nan(nT, nP);
    DfGlydFinal  = nan(nT, nP);

    for iP = 1:nP
        for iT = 1:nT
            P_now = P_list_MPa(iP) * 1e6;
            T_now = T_list_C(iT) + 273.15;
            tagPT = sprintf('P%02dT%03d', round(P_list_MPa(iP)), round(T_list_C(iT)));

            fprintf('\n=== %s : O-ring ===\n', tagPT);
            oringOpts = base;
            oringOpts.useGlydRing = false;
            oringOpts.P_max = P_now;
            oringOpts.T_service = T_now;
            oringOpts.nameSuffix = "oring_" + tagPT;
            [~, tO, rO] = main_seal(1, oringOpts);

            fprintf('\n=== %s : Glyd-ring ===\n', tagPT);
            glydOpts = base;
            glydOpts.useGlydRing = true;
            glydOpts.P_max = P_now;
            glydOpts.T_service = T_now;
            glydOpts.nameSuffix = "glyd_" + tagPT;
            [~, tG, rG] = main_seal(1, glydOpts);

            leakOring(iT, iP)    = safe_leak_time(tO, rO, Q_allow);
            leakGlyd(iT, iP)     = safe_leak_time(tG, rG, Q_allow);
            QpOringFinal(iT, iP) = safe_last(rO, 'leakage_Q_poiseuille');
            QpGlydFinal(iT, iP)  = safe_last(rG, 'leakage_Q_poiseuille');
            DfOringFinal(iT, iP) = rO.Df_max(end);
            DfGlydFinal(iT, iP)  = rG.Df_max(end);
        end
    end

    envelope.P_list_MPa = P_list_MPa;
    envelope.T_list_C   = T_list_C;
    envelope.Q_allow    = Q_allow;
    envelope.leakOring  = leakOring;
    envelope.leakGlyd   = leakGlyd;
    envelope.lifeRatio  = leakGlyd ./ max(leakOring, eps);
    envelope.QpOringFinal = QpOringFinal;
    envelope.QpGlydFinal  = QpGlydFinal;
    envelope.DfOringFinal = DfOringFinal;
    envelope.DfGlydFinal  = DfGlydFinal;

    envelope.summary = make_summary(P_list_MPa, T_list_C, leakOring, leakGlyd, ...
        QpOringFinal, QpGlydFinal);

    fig = plot_envelope(P_list_MPa, T_list_C, envelope);
    outDir = fullfile(string(base.saveRoot), "figures");
    if ~exist(outDir, 'dir'); mkdir(outDir); end
    outFile = fullfile(outDir, "PT_envelope_glyd_vs_oring.png");
    exportgraphics(fig, outFile, 'Resolution', 300);
    envelope.figure = outFile;

    summaryFile = fullfile(string(base.saveRoot), "PT_envelope_summary.csv");
    writetable(envelope.summary, summaryFile);
    envelope.summaryFile = summaryFile;

    disp(envelope.summary);
    fprintf('Saved figure : %s\n', outFile);
    fprintf('Saved summary: %s\n', summaryFile);
end

function tbl = make_summary(Plist, Tlist, leakO, leakG, qpO, qpG)
    nP = numel(Plist); nT = numel(Tlist);
    P_MPa = []; T_C = []; LeakO = []; LeakG = []; LifeRatio = [];
    FinalQpO = []; FinalQpG = [];
    for iP = 1:nP
        for iT = 1:nT
            P_MPa(end+1, 1)     = Plist(iP); %#ok<AGROW>
            T_C(end+1, 1)       = Tlist(iT); %#ok<AGROW>
            LeakO(end+1, 1)     = leakO(iT, iP); %#ok<AGROW>
            LeakG(end+1, 1)     = leakG(iT, iP); %#ok<AGROW>
            LifeRatio(end+1, 1) = leakG(iT, iP) / max(leakO(iT, iP), eps); %#ok<AGROW>
            FinalQpO(end+1, 1)  = qpO(iT, iP); %#ok<AGROW>
            FinalQpG(end+1, 1)  = qpG(iT, iP); %#ok<AGROW>
        end
    end
    tbl = table(P_MPa, T_C, LeakO, LeakG, LifeRatio, FinalQpO, FinalQpG);
end

function fig = plot_envelope(Plist, Tlist, env)
    fig = figure('Color', 'w', 'Position', [80 80 1200 880]);

    subplot(2,2,1)
    plot_heatmap(Plist, Tlist, env.leakOring, 'O-ring leak time [days]');

    subplot(2,2,2)
    plot_heatmap(Plist, Tlist, env.leakGlyd,  'Glyd-ring leak time [days]');

    subplot(2,2,3)
    plot_heatmap(Plist, Tlist, env.lifeRatio, 'Life ratio Glyd / O-ring');

    subplot(2,2,4)
    plot_heatmap(Plist, Tlist, log10(max(env.QpGlydFinal, realmin)) - ...
        log10(max(env.QpOringFinal, realmin)), 'log_{10}(Q_P^{glyd} / Q_P^{oring})');

    sgtitle('Service Envelope: O-ring vs Glyd-ring Lifetime')
end

function plot_heatmap(Plist, Tlist, M, ttl)
    imagesc(Plist, Tlist, M);
    set(gca, 'YDir', 'normal');
    xlabel('Pressure [MPa]');
    ylabel('Temperature [\circC]');
    title(ttl);
    colorbar
    colormap(gca, parula)
    xticks(Plist); yticks(Tlist);
    [nT, nP] = size(M);
    for iP = 1:nP
        for iT = 1:nT
            val = M(iT, iP);
            if isnan(val)
                txt = 'NaN';
            elseif abs(val) >= 100
                txt = sprintf('%.0f', val);
            else
                txt = sprintf('%.2f', val);
            end
            text(Plist(iP), Tlist(iT), txt, ...
                'HorizontalAlignment', 'center', ...
                'FontSize', 9, 'Color', 'w', 'FontWeight', 'bold');
        end
    end
end

function tleak = safe_leak_time(tvec, results, Q_allow)
    q = safe_series(results, 'leakage_Q_poiseuille', size(tvec));
    idx = find(q >= Q_allow, 1, 'first');
    if isempty(idx)
        tleak = tvec(end) / 86400;
    else
        tleak = tvec(idx) / 86400;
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

function value = get_option(s, name, defaultValue)
    if isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = defaultValue;
    end
end
