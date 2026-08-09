function output = run_seal_study(study)
%RUN_SEAL_STUDY Canonical entry point for the public source release.
%
% Examples:
%   run_seal_study("quick")       % coarse three-case smoke test
%   run_seal_study("baseline")    % O-ring versus composite seal
%   run_seal_study("thickness")   % fixed-total-height PTFE sweep
%   run_seal_study("squeeze")     % installation-squeeze sweep
%   run_seal_study("envelope")    % pressure-temperature sweep
%   run_seal_study("controls")    % reviewer-requested control cases
%   run_seal_study("manuscript")  % four principal numerical studies

if nargin < 1 || isempty(study)
    study = "quick";
end

root = fileparts(mfilename('fullpath'));
startDir = pwd;
cleanup = onCleanup(@() cd(startDir)); %#ok<NASGU>
cd(root);
addpath(genpath(root));

switch lower(string(study))
    case "quick"
        output = run_minimal_reproduction();
    case "baseline"
        output = run_glyd_vs_oring();
    case "thickness"
        output = run_glyd_thickness_sweep();
    case "squeeze"
        output = run_squeeze_sweep_glyd_vs_oring();
    case "envelope"
        output = run_PT_envelope_glyd_vs_oring();
    case "controls"
        output = run_PES_required_controls("all");
    case "manuscript"
        output = struct();
        output.baseline = run_glyd_vs_oring();
        output.thickness = run_glyd_thickness_sweep();
        output.squeeze = run_squeeze_sweep_glyd_vs_oring();
        output.envelope = run_PT_envelope_glyd_vs_oring();
    otherwise
        error('Unknown study "%s". See help run_seal_study.', study);
end
end
