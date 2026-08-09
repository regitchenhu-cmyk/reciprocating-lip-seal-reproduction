function out = run_diffusion_benchmark()
%RUN_DIFFUSION_BENCHMARK Verify FluidDiffusion against a finite-slab solution.
%
% The 2-D Q9 domain has c=1 at x=0, c=0 at x=L, and zero normal flux
% at y=0 and y=Ly. With constant diffusivity and phi=0, the numerical
% solution should recover the one-dimensional Fourier-series solution.

projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot, fullfile(projectRoot, 'Shapes'), ...
    fullfile(projectRoot, 'Models'));
if isempty(gcp('nocreate'))
    try
        parpool("Threads", 4);
    catch
        parpool("Processes", 2);
    end
end

L = 3.5e-3;
Ly = 0.5e-3;
D = 6e-13;
NxSet = [10, 20, 40];
Ny = 2;
FoSamples = [0.02, 0.05, 0.10];
FoEnd = max(FoSamples);
nSteps = 250;
dt = (FoEnd * L^2 / D) / nSteps;
sampleSteps = round(FoSamples / FoEnd * nSteps);

summary = table();
profiles = table();

for iMesh = 1:numel(NxSet)
    Nx = NxSet(iMesh);
    [mesh, physics, cType, cStep] = make_problem(Nx, Ny, L, Ly, D);
    allNodes = mesh.GetAllNodesForGroup(mesh.getGroupIndex("Internal"));
    cDofs = physics.dofSpace.getDofIndices(cType, allNodes);
    [massMatrix, diffusionMatrix] = extract_operators(physics, cStep, dt);

    leftNodes = mesh.Nodegroups{mesh.getNodeGroupIndex("Left")}.Nodes;
    rightNodes = mesh.Nodegroups{mesh.getNodeGroupIndex("Right")}.Nodes;
    boundaryDofs = [physics.dofSpace.getDofIndices(cType, leftNodes); ...
        physics.dofSpace.getDofIndices(cType, rightNodes)];
    boundaryValues = [ones(numel(leftNodes), 1); zeros(numel(rightNodes), 1)];
    freeDofs = setdiff((1:size(massMatrix, 1))', boundaryDofs);
    stepMatrix = massMatrix / dt + diffusionMatrix;
    freeSolver = decomposition(stepMatrix(freeDofs, freeDofs), 'lu');
    cOld = zeros(size(massMatrix, 1), 1);

    for step = 1:nSteps
        cNew = zeros(size(cOld));
        cNew(boundaryDofs) = boundaryValues;
        rhs = massMatrix(freeDofs, :) * cOld / dt ...
            - stepMatrix(freeDofs, boundaryDofs) * boundaryValues;
        cNew(freeDofs) = freeSolver \ rhs;
        cOld = cNew;

        sampleIndex = find(sampleSteps == step, 1);
        if isempty(sampleIndex)
            continue;
        end

        Fo = FoSamples(sampleIndex);
        time = step * dt;
        cAll = cOld(cDofs);
        xy = mesh.Nodes(allNodes, :);
        [xVals, cNum, transverseStd] = reduce_to_x(xy, cAll);
        cExact = finite_slab_solution(xVals, L, D, time, 1000);
        err = cNum - cExact;

        row = table(Nx, Ny, Fo, time / 86400, dt, ...
            sqrt(mean(err.^2)), norm(err) / max(norm(cExact), eps), ...
            max(abs(err)), max(transverseStd), ...
            'VariableNames', {'Nx', 'Ny', 'FourierNumber', 'time_days', ...
            'dt_s', 'RMSE', 'relative_L2', 'max_abs_error', ...
            'max_transverse_std'});
        summary = [summary; row]; %#ok<AGROW>

        n = numel(xVals);
        block = table(repmat(Nx, n, 1), repmat(Ny, n, 1), ...
            repmat(Fo, n, 1), repmat(time / 86400, n, 1), ...
            xVals * 1e3, cNum, cExact, err, ...
            'VariableNames', {'Nx', 'Ny', 'FourierNumber', 'time_days', ...
            'x_mm', 'C_numerical', 'C_analytical', 'error'});
        profiles = [profiles; block]; %#ok<AGROW>
    end
end

timeSummary = table();
tEnd = FoEnd * L^2 / D;
for nTimeSteps = [125, 250, 500, 1000]
    dtCase = tEnd / nTimeSteps;
    stepMatrix = massMatrix / dtCase + diffusionMatrix;
    freeSolver = decomposition(stepMatrix(freeDofs, freeDofs), 'lu');
    cOld = zeros(size(massMatrix, 1), 1);
    for step = 1:nTimeSteps
        cNew = zeros(size(cOld));
        cNew(boundaryDofs) = boundaryValues;
        rhs = massMatrix(freeDofs, :) * cOld / dtCase ...
            - stepMatrix(freeDofs, boundaryDofs) * boundaryValues;
        cNew(freeDofs) = freeSolver \ rhs;
        cOld = cNew;
    end
    cAll = cOld(cDofs);
    xy = mesh.Nodes(allNodes, :);
    [xVals, cNum, transverseStd] = reduce_to_x(xy, cAll);
    cExact = finite_slab_solution(xVals, L, D, tEnd, 1000);
    err = cNum - cExact;
    row = table(nTimeSteps, dtCase, sqrt(mean(err.^2)), ...
        norm(err) / max(norm(cExact), eps), max(abs(err)), ...
        max(transverseStd), ...
        'VariableNames', {'steps', 'dt_s', 'RMSE', 'relative_L2', ...
        'max_abs_error', 'max_transverse_std'});
    timeSummary = [timeSummary; row]; %#ok<AGROW>
end

outDir = fullfile(projectRoot, "Results_PES_Controls");
if ~isfolder(outDir)
    mkdir(outDir);
end
writetable(summary, fullfile(outDir, "diffusion_benchmark_summary.csv"));
writetable(profiles, fullfile(outDir, "diffusion_benchmark_profiles.csv"));
writetable(timeSummary, fullfile(outDir, "diffusion_benchmark_time_convergence.csv"));
save(fullfile(outDir, "diffusion_benchmark.mat"), "summary", "profiles", "timeSummary", ...
    "L", "Ly", "D", "NxSet", "Ny", "FoSamples", "nSteps", "dt");

out.summary = summary;
out.profiles = profiles;
out.time_convergence = timeSummary;
disp(summary);
disp(timeSummary);
end

function [mesh, physics, cType, cStep] = make_problem(Nx, Ny, L, Ly, D)
meshIn.type = "Seal";
meshIn.Nx = Nx;
meshIn.Ny = Ny;
meshIn.Lx = L;
meshIn.Ly = Ly;
meshIn.ipcount1D = 3;
meshIn.zeroWeight = false;
meshIn.grooveDepth = 0;
mesh = Mesh(meshIn);
mesh.check();

dofsIn.dofs = {"dx", "dy", "CL", "phi"};
dofsIn.Step = [2, 2, 1, 2];

physicsIn{1}.type = "FluidDiffusion";
physicsIn{1}.Egroup = "Internal";
physicsIn{1}.DL = D;
physicsIn{1}.kmin = 1;
physicsIn{1}.DL_crack = D;

physicsIn{2}.type = "Constrainer";
physicsIn{2}.Ngroup = "Left";
physicsIn{2}.dofs = {"CL"};
physicsIn{2}.conVal = 1;

physicsIn{3}.type = "Constrainer";
physicsIn{3}.Ngroup = "Right";
physicsIn{3}.dofs = {"CL"};
physicsIn{3}.conVal = 0;

physics = Physics(mesh, physicsIn, dofsIn);
physics.time = 0;
[cType, cStep] = physics.dofSpace.getDofType({"CL"});
end

function [massMatrix, diffusionMatrix] = extract_operators(physics, cStep, dt)
physics.StateVec{cStep}(:) = 0;
physics.StateVec_Old{cStep}(:) = 0;
physics.dt = dt;
evalc('physics.Assemble(cStep);');
matrixDt = physics.K{cStep};
physics.dt = 2 * dt;
evalc('physics.Assemble(cStep);');
matrix2Dt = physics.K{cStep};

massMatrix = 2 * dt * (matrixDt - matrix2Dt);
diffusionMatrix = 2 * matrix2Dt - matrixDt;
massMatrix = (massMatrix + massMatrix') / 2;
diffusionMatrix = (diffusionMatrix + diffusionMatrix') / 2;
end

function [xVals, cMean, cStd] = reduce_to_x(xy, c)
[xVals, ~, xGroup] = unique(xy(:, 1));
cMean = accumarray(xGroup, c, [], @mean);
cStd = accumarray(xGroup, c, [], @std);
end

function c = finite_slab_solution(x, L, D, t, nTerms)
n = (1:nTerms)';
decay = exp(-D * (n * pi / L).^2 * t) ./ n;
series = sum(decay .* sin(n * pi * (x(:)' / L)), 1)';
c = 1 - x(:) / L - (2 / pi) * series;
c(abs(x) < 10 * eps(L)) = 1;
c(abs(x - L) < 10 * eps(L)) = 0;
end
