function results = De_Laval_Nozzle_Flow(userSettings)
%DE_LAVAL_NOZZLE_FLOW Run a quasi-one-dimensional de Laval nozzle study.
%
%   RESULTS = DE_LAVAL_NOZZLE_FLOW() runs the default study.
%   RESULTS = DE_LAVAL_NOZZLE_FLOW(SETTINGS) overrides any default setting
%   with a field of the input structure SETTINGS.
%
% The conservative governing equations, nondimensional variables, nozzle
% geometry, initial conditions, boundary conditions, CFL restriction, and
% MacCormack predictor-corrector algorithm follow Chapter 7 of:
%
%   J. D. Anderson, Computational Fluid Dynamics: The Basics with
%   Applications, McGraw-Hill, 1995, Chapter 7.
%
% The code adds analytical area-Mach and normal-shock verification,
% convergence diagnostics, parameter studies, and reproducible exports.
% See README.md for the equation-by-equation comparison with the textbook.

if nargin < 1
    userSettings = struct;
end
assert(isstruct(userSettings),'SETTINGS must be a structure.')

results = runDeLavalStudy(userSettings);
end

function results = runDeLavalStudy(userSettings)
%RUNDELAVALSTUDY Solve, verify, plot, and optionally export the study.
%
% This driver performs the following calculations:
%   1. isentropic subsonic-supersonic nozzle flow;
%   2. subsonic-supersonic-subsonic flow with a normal shock;
%   3. comparison with area-Mach, isentropic, and normal-shock theory;
%   4. exit-pressure study;
%   5. artificial-viscosity study;
%   6. CFL stability and convergence-rate study.

settings = completeSettings(userSettings);

if ~settings.runParameterSweeps
    settings.exitPressureSweep = [];
    settings.artificialViscositySweep = [];
    settings.CFLSweep = [];
end

thisDirectory = fileparts(mfilename('fullpath'));
if isempty(settings.outputDirectory)
    outputDirectory = fullfile(thisDirectory,'results');
else
    outputDirectory = settings.outputDirectory;
end
if settings.saveResults && ~exist(outputDirectory,'dir')
    mkdir(outputDirectory)
end

fprintf('\nQuasi-one-dimensional de Laval nozzle study\n')
fprintf('Conservative MacCormack solver (Anderson, Chapter 7)\n')

base.gamma = 1.4;
base.numberOfNodes = settings.numberOfNodes;
base.CFL = settings.CFL;
base.maximumIterations = settings.maximumIterations;
base.minimumIterations = settings.minimumIterations;
base.convergenceTolerance = settings.convergenceTolerance;
base.displayEvery = settings.displayEvery;
base.verbose = settings.verbose;
base.dissipationForm = settings.dissipationForm;

%% Case I: isentropic flow with a supersonic exit
isentropicConfig = base;
isentropicConfig.outletType = 'supersonic';
isentropicConfig.initialCondition = 'isentropic';
isentropicConfig.artificialViscosity = 0;
isentropic = solve_de_laval(isentropicConfig);
isentropicTheory = de_laval_theory( ...
    isentropic.x,isentropic.area,base.gamma);

interior = 2:numel(isentropic.x)-1;
isentropicMachL2ErrorPercent = 100*norm( ...
    isentropic.Mach(interior)-isentropicTheory.isentropic.Mach(interior),2) ...
    /norm(isentropicTheory.isentropic.Mach(interior),2);
isentropicPressureL2ErrorPercent = 100*norm( ...
    isentropic.pressure(interior) ...
    - isentropicTheory.isentropic.pressure(interior),2) ...
    /norm(isentropicTheory.isentropic.pressure(interior),2);

%% Case II: shock wave and artificial viscosity
shockConfig = base;
shockConfig.outletType = 'subsonic-pressure';
shockConfig.initialCondition = 'shock';
shockConfig.exitPressure = settings.referenceExitPressure;
shockConfig.artificialViscosity = settings.referenceArtificialViscosity;
shock = solve_de_laval(shockConfig);
shockTheory = de_laval_theory(shock.x,shock.area,base.gamma, ...
    settings.referenceExitPressure);

if shockTheory.shock.exists && shock.stable
    shockPositionAbsoluteError = abs( ...
        shock.shock.x-shockTheory.shock.xShock);
    nozzleLength = shock.x(end)-shock.x(1);
    shockPositionErrorPercentOfLength = ...
        100*shockPositionAbsoluteError/nozzleLength;
    shockStrengthErrorPercent = 100*abs( ...
        shock.shock.pressureRatio-shockTheory.shock.pressureRatio) ...
        /shockTheory.shock.pressureRatio;
else
    shockPositionAbsoluteError = NaN;
    shockPositionErrorPercentOfLength = NaN;
    shockStrengthErrorPercent = NaN;
end

%% Quantify the effect of exit pressure
pressureRatios = settings.exitPressureSweep(:);
numberOfPressures = numel(pressureRatios);
pressureSolutions = cell(numberOfPressures,1);
pressureConverged = false(numberOfPressures,1);
pressureStable = false(numberOfPressures,1);
pressureIterations = nan(numberOfPressures,1);
numericalShockX = nan(numberOfPressures,1);
theoreticalShockX = nan(numberOfPressures,1);
numericalPressureRatio = nan(numberOfPressures,1);
theoreticalPressureRatio = nan(numberOfPressures,1);
shockThickness = nan(numberOfPressures,1);

fprintf('\nExit-pressure sweep\n')
for k = 1:numberOfPressures
    sweepConfig = shockConfig;
    sweepConfig.exitPressure = pressureRatios(k);
    sweepConfig.verbose = false;
    pressureSolutions{k} = solve_de_laval(sweepConfig);
    localTheory = de_laval_theory(pressureSolutions{k}.x, ...
        pressureSolutions{k}.area,base.gamma,pressureRatios(k));

    pressureConverged(k) = pressureSolutions{k}.converged;
    pressureStable(k) = pressureSolutions{k}.stable;
    pressureIterations(k) = pressureSolutions{k}.iterations;
    if pressureSolutions{k}.stable
        numericalShockX(k) = pressureSolutions{k}.shock.x;
        numericalPressureRatio(k) = ...
            pressureSolutions{k}.shock.pressureRatio;
        shockThickness(k) = pressureSolutions{k}.shock.thickness;
    end
    if localTheory.shock.exists
        theoreticalShockX(k) = localTheory.shock.xShock;
        theoreticalPressureRatio(k) = localTheory.shock.pressureRatio;
    end
end

exitPressureTable = table(pressureRatios,pressureConverged,pressureStable, ...
    pressureIterations,numericalShockX,theoreticalShockX, ...
    numericalPressureRatio,theoreticalPressureRatio,shockThickness, ...
    'VariableNames',{'ExitPressureRatio','Converged','Stable','Iterations', ...
    'NumericalShockX','TheoreticalShockX','NumericalP2OverP1', ...
    'TheoreticalP2OverP1','ShockThickness'});
disp(exitPressureTable)

%% Quantify the effect of artificial viscosity
viscosityValues = settings.artificialViscositySweep(:);
numberOfViscosities = numel(viscosityValues);
viscositySolutions = cell(numberOfViscosities,1);
viscosityConverged = false(numberOfViscosities,1);
viscosityStable = false(numberOfViscosities,1);
viscosityIterations = nan(numberOfViscosities,1);
viscosityShockX = nan(numberOfViscosities,1);
viscosityPressureRatio = nan(numberOfViscosities,1);
viscosityShockThickness = nan(numberOfViscosities,1);
viscosityFinalResidual = nan(numberOfViscosities,1);

fprintf('\nArtificial-viscosity sweep\n')
for k = 1:numberOfViscosities
    sweepConfig = shockConfig;
    sweepConfig.artificialViscosity = viscosityValues(k);
    sweepConfig.verbose = false;
    viscositySolutions{k} = solve_de_laval(sweepConfig);
    viscosityConverged(k) = viscositySolutions{k}.converged;
    viscosityStable(k) = viscositySolutions{k}.stable;
    viscosityIterations(k) = viscositySolutions{k}.iterations;
    viscosityFinalResidual(k) = viscositySolutions{k}.finalResidual;
    if viscositySolutions{k}.stable
        viscosityShockX(k) = viscositySolutions{k}.shock.x;
        viscosityPressureRatio(k) = ...
            viscositySolutions{k}.shock.pressureRatio;
        viscosityShockThickness(k) = ...
            viscositySolutions{k}.shock.thickness;
    end
end

artificialViscosityTable = table(viscosityValues,viscosityConverged, ...
    viscosityStable,viscosityIterations,viscosityFinalResidual, ...
    viscosityShockX,viscosityPressureRatio,viscosityShockThickness, ...
    'VariableNames',{'ArtificialViscosity','Converged','Stable', ...
    'Iterations','FinalResidual','ShockX','P2OverP1','ShockThickness'});
disp(artificialViscosityTable)

%% Stability and convergence-rate study
CFLValues = settings.CFLSweep(:);
numberOfCFLValues = numel(CFLValues);
CFLConverged = false(numberOfCFLValues,1);
CFLStable = false(numberOfCFLValues,1);
CFLIterations = nan(numberOfCFLValues,1);
CFLFinalResidual = nan(numberOfCFLValues,1);
CFLDecadesPer1000Iterations = nan(numberOfCFLValues,1);
CFLHistories = cell(numberOfCFLValues,1);

fprintf('\nCFL stability and convergence sweep\n')
for k = 1:numberOfCFLValues
    sweepConfig = shockConfig;
    sweepConfig.CFL = CFLValues(k);
    sweepConfig.verbose = false;
    localSolution = solve_de_laval(sweepConfig);
    CFLConverged(k) = localSolution.converged;
    CFLStable(k) = localSolution.stable;
    CFLIterations(k) = localSolution.iterations;
    CFLFinalResidual(k) = localSolution.finalResidual;
    CFLHistories{k} = localSolution.history.residual;
    CFLDecadesPer1000Iterations(k) = convergenceRate( ...
        localSolution.history.residual);
end

stabilityTable = table(CFLValues,CFLConverged,CFLStable,CFLIterations, ...
    CFLFinalResidual,CFLDecadesPer1000Iterations, ...
    'VariableNames',{'CFL','Converged','Stable','Iterations', ...
    'FinalResidual','ResidualDecadesPer1000Iterations'});
disp(stabilityTable)

%% Baseline summary
caseName = {'Isentropic';'Shock'};
converged = [isentropic.converged;shock.converged];
stable = [isentropic.stable;shock.stable];
iterations = [isentropic.iterations;shock.iterations];
finalResidual = [isentropic.finalResidual;shock.finalResidual];
massFlowImbalancePercent = [isentropic.massFlowImbalancePercent; ...
    shock.massFlowImbalancePercent];
baselineTable = table(caseName,converged,stable,iterations,finalResidual, ...
    massFlowImbalancePercent);
disp(baselineTable)

fprintf('\nIsentropic Mach L2 error       : %.3f %%\n', ...
    isentropicMachL2ErrorPercent)
fprintf('Isentropic pressure L2 error   : %.3f %%\n', ...
    isentropicPressureL2ErrorPercent)
fprintf('Shock-position absolute error  : %.5f\n', ...
    shockPositionAbsoluteError)
fprintf('Shock-position error           : %.3f %% of nozzle length\n', ...
    shockPositionErrorPercentOfLength)
fprintf('Shock-strength error (p2/p1)   : %.3f %%\n', ...
    shockStrengthErrorPercent)

%% Plots
if settings.makePlots
    figures = makeStudyPlots(settings,isentropic,isentropicTheory, ...
        shock,shockTheory,exitPressureTable,artificialViscosityTable, ...
        stabilityTable,CFLHistories);
else
    figures = [];
end

%% Return and save everything
results.softwareVersion = '1.0.0';
results.settings = settings;
results.isentropic = isentropic;
results.isentropicTheory = isentropicTheory;
results.shock = shock;
results.shockTheory = shockTheory;
results.exitPressureTable = exitPressureTable;
results.artificialViscosityTable = artificialViscosityTable;
results.stabilityTable = stabilityTable;
results.baselineTable = baselineTable;
results.isentropicMachL2ErrorPercent = isentropicMachL2ErrorPercent;
results.isentropicPressureL2ErrorPercent = ...
    isentropicPressureL2ErrorPercent;
results.shockPositionAbsoluteError = shockPositionAbsoluteError;
results.shockPositionErrorPercentOfLength = ...
    shockPositionErrorPercentOfLength;
results.shockStrengthErrorPercent = shockStrengthErrorPercent;

if settings.saveResults
    save(fullfile(outputDirectory,'de_laval_results.mat'),'results')
    writetable(exitPressureTable,fullfile(outputDirectory, ...
        'exit_pressure_study.csv'))
    writetable(artificialViscosityTable,fullfile(outputDirectory, ...
        'artificial_viscosity_study.csv'))
    writetable(stabilityTable,fullfile(outputDirectory, ...
        'stability_study.csv'))
    writetable(baselineTable,fullfile(outputDirectory, ...
        'baseline_summary.csv'))
    saveStudyFigures(figures,outputDirectory)
end
end

function settings = completeSettings(settings)
settings = setDefault(settings,'numberOfNodes',121);
settings = setDefault(settings,'CFL',0.5);
settings = setDefault(settings,'maximumIterations',20000);
settings = setDefault(settings,'minimumIterations',500);
settings = setDefault(settings,'convergenceTolerance',1e-8);
settings = setDefault(settings,'displayEvery',1000);
settings = setDefault(settings,'verbose',true);
settings = setDefault(settings,'referenceExitPressure',0.6784);
settings = setDefault(settings,'referenceArtificialViscosity',0.20);
settings = setDefault(settings,'dissipationForm','flux');
settings = setDefault(settings,'exitPressureSweep', ...
    [0.58,0.62,0.6784,0.72,0.78]);
settings = setDefault(settings,'artificialViscositySweep', ...
    [0.02,0.05,0.10,0.20,0.30]);
settings = setDefault(settings,'CFLSweep',[0.2,0.4,0.6,0.8,1.0,1.2]);
settings = setDefault(settings,'runParameterSweeps',true);
settings = setDefault(settings,'makePlots',true);
settings = setDefault(settings,'saveResults',false);
settings = setDefault(settings,'figureVisibility','on');
settings = setDefault(settings,'outputDirectory','');
end

function settings = setDefault(settings,name,value)
if ~isfield(settings,name) || isempty(settings.(name))
    settings.(name) = value;
end
end

function rate = convergenceRate(residual)
valid = find(isfinite(residual) & residual > 0);
if numel(valid) < 20
    rate = NaN;
    return
end
valid = valid(max(1,round(numel(valid)/2)):end);
coefficients = polyfit(valid(:),log10(residual(valid)),1);
rate = -1000*coefficients(1);
end

function figures = makeStudyPlots(settings,isentropic,theory,shock, ...
    shockTheory,exitPressureTable,viscosityTable,stabilityTable,CFLHistories)
visibility = settings.figureVisibility;

figures(1) = figure('Visible',visibility, ...
    'Name','Isentropic nozzle verification');
subplot(2,2,1)
plot(isentropic.x,isentropic.Mach,'LineWidth',1.8)
hold on
plot(isentropic.x,theory.isentropic.Mach,'--','LineWidth',1.5)
grid on; box on
xlabel('x'); ylabel('M'); title('Mach number')
legend('MacCormack','Isentropic theory','Location','best')

subplot(2,2,2)
plot(isentropic.x,isentropic.pressure,'LineWidth',1.8)
hold on
plot(isentropic.x,theory.isentropic.pressure,'--','LineWidth',1.5)
grid on; box on
xlabel('x'); ylabel('p/p_0'); title('Static pressure')

subplot(2,2,3)
plot(isentropic.x,isentropic.temperature,'LineWidth',1.8)
hold on
plot(isentropic.x,theory.isentropic.temperature,'--','LineWidth',1.5)
grid on; box on
xlabel('x'); ylabel('T/T_0'); title('Static temperature')

subplot(2,2,4)
plot(isentropic.x,isentropic.massFlow,'LineWidth',1.8)
hold on
plot(isentropic.x,theory.isentropic.massFlow,'--','LineWidth',1.5)
grid on; box on
xlabel('x'); ylabel('\rho V A'); title('Mass-flow conservation')

figures(2) = figure('Visible',visibility, ...
    'Name','Normal-shock nozzle verification');
subplot(2,2,1)
plot(shock.x,shock.Mach,'LineWidth',1.8)
hold on
if shockTheory.shock.exists
    plot(shock.x,shockTheory.shock.Mach,'--','LineWidth',1.5)
    xline(shockTheory.shock.xShock,':','Theory shock')
end
grid on; box on
xlabel('x'); ylabel('M'); title('Mach number')
legend('MacCormack','Quasi-1D theory','Location','best')

subplot(2,2,2)
plot(shock.x,shock.pressure,'LineWidth',1.8)
hold on
if shockTheory.shock.exists
    plot(shock.x,shockTheory.shock.pressure,'--','LineWidth',1.5)
end
grid on; box on
xlabel('x'); ylabel('p/p_0'); title('Static pressure and shock')

subplot(2,2,3)
plot(shock.x,shock.rho,'LineWidth',1.8)
hold on
if shockTheory.shock.exists
    plot(shock.x,shockTheory.shock.rho,'--','LineWidth',1.5)
end
grid on; box on
xlabel('x'); ylabel('\rho/\rho_0'); title('Density')

subplot(2,2,4)
semilogy(shock.history.residual,'LineWidth',1.5)
hold on
semilogy(isentropic.history.residual,'--','LineWidth',1.5)
grid on; box on
xlabel('Iteration'); ylabel('Normalized update')
title('Convergence history')
legend('Shock','Isentropic','Location','best')

% A baseline-only run is useful for unit tests and quick solver checks.
if isempty(exitPressureTable)
    return
end

figures(3) = figure('Visible',visibility, ...
    'Name','Exit-pressure study');
subplot(1,2,1)
plot(exitPressureTable.ExitPressureRatio, ...
    exitPressureTable.NumericalShockX,'o-','LineWidth',1.8)
hold on
plot(exitPressureTable.ExitPressureRatio, ...
    exitPressureTable.TheoreticalShockX,'s--','LineWidth',1.5)
grid on; box on
xlabel('p_e/p_0'); ylabel('Shock location, x_s')
title('Back pressure moves the shock')
legend('MacCormack','Theory','Location','best')

subplot(1,2,2)
plot(exitPressureTable.ExitPressureRatio, ...
    exitPressureTable.NumericalP2OverP1,'o-','LineWidth',1.8)
hold on
plot(exitPressureTable.ExitPressureRatio, ...
    exitPressureTable.TheoreticalP2OverP1,'s--','LineWidth',1.5)
grid on; box on
xlabel('p_e/p_0'); ylabel('Shock strength, p_2/p_1')
title('Shock strength versus back pressure')

figures(4) = figure('Visible',visibility, ...
    'Name','Artificial-viscosity study');

yyaxis left
plot(viscosityTable.ArtificialViscosity, ...
    viscosityTable.P2OverP1,'o-','LineWidth',1.8)
ylabel('Measured p_2/p_1')

yyaxis right
plot(viscosityTable.ArtificialViscosity, ...
    viscosityTable.ShockThickness,'s--','LineWidth',1.8)
ylabel('Shock thickness, \Delta x_s')

% Make both y-axes black.
ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'k';

grid on
box on
xlabel('Artificial-viscosity coefficient C_x')
title('Dissipation stabilizes but smears the shock')

figures(5) = figure('Visible',visibility, ...
    'Name','CFL stability study');
hold on
for k = 1:height(stabilityTable)
    history = CFLHistories{k};
    semilogy(history,'LineWidth',1.4, ...
        'DisplayName',sprintf('CFL = %.1f',stabilityTable.CFL(k)))
end
grid on; box on
xlabel('Iteration'); ylabel('Normalized update')
set(gca,'XScale','log','YScale','log')
title('Stability and convergence-rate comparison')
legend('Location','best')
end

function saveStudyFigures(figures,outputDirectory)
names = {'isentropic_verification','shock_verification', ...
    'exit_pressure_study','artificial_viscosity_study','CFL_study'};
for k = 1:numel(figures)
    saveas(figures(k),fullfile(outputDirectory,sprintf( ...
        '%s.png',names{k})))
end
end

function result = solve_de_laval(userConfig)
%SOLVE_DE_LAVAL Conservative quasi-1D de Laval nozzle solver.
%
% result = solve_de_laval(config)
%
% The equations and nondimensionalization follow Anderson (1995), Chapter 7.
% MacCormack's predictor-corrector method advances the conservative state
%
%   U1 = rho*A
%   U2 = rho*A*V
%   U3 = rho*A*(T/(gamma-1) + gamma*V^2/2)
%
% to steady state. For a subsonic outlet, one characteristic enters the
% domain and config.exitPressure specifies p_e/p_0. The 'anderson'
% dissipation option reproduces the Chapter 7 pressure-switch term; 'flux'
% uses the same sensor in a globally conservative face-flux extension.

if nargin < 1
    userConfig = struct;
end

cfg = completeConfiguration(userConfig);
validateConfiguration(cfg)

x = linspace(0,3,cfg.numberOfNodes);
dx = x(2)-x(1);
A = 1 + 2.2*(x-1.5).^2;
dAdx = 4.4*(x-1.5);

[rho,V,T] = initialPrimitiveState(x,A,cfg.initialCondition);
U = primitiveToConservative(rho,V,T,A,cfg.gamma);
U = applyBoundaryConditions(U,A,cfg);

residualHistory = nan(cfg.maximumIterations,1);
massFlowVariationHistory = nan(cfg.maximumIterations,1);
timeStepHistory = nan(cfg.maximumIterations,1);
pseudoTime = 0;
converged = false;
stable = true;
failureMessage = '';

ticID = tic;
for iteration = 1:cfg.maximumIterations
    [rho,V,T,p] = conservativeToPrimitive(U,A,cfg.gamma);
    if any(~isfinite([rho,V,T,p]),'all') || ...
            any(rho <= 0) || any(T <= 0) || any(p <= 0)
        stable = false;
        failureMessage = 'Non-physical density, temperature, or pressure.';
        break
    end

    localWaveSpeed = abs(V)+sqrt(T);
    dt = cfg.CFL*dx/max(localWaveSpeed);
    [F,J] = fluxAndSource(U,p,dAdx,cfg.gamma);
    artificialOld = artificialDissipation(U,p, ...
        cfg.artificialViscosity,cfg.dissipationForm);

    % Predictor: forward spatial difference.
    predicted = U;
    predicted(:,2:end-1) = U(:,2:end-1) ...
        - dt/dx*(F(:,3:end)-F(:,2:end-1)) ...
        + dt*J(:,2:end-1) + artificialOld(:,2:end-1);
    predicted = applyBoundaryConditions(predicted,A,cfg);

    [rhoPredicted,~,TPredicted,pPredicted] = ...
        conservativeToPrimitive(predicted,A,cfg.gamma);
    if any(~isfinite([rhoPredicted,TPredicted,pPredicted]),'all') || ...
            any(rhoPredicted <= 0) || any(TPredicted <= 0) || ...
            any(pPredicted <= 0)
        stable = false;
        failureMessage = ['Predictor produced a non-physical state. ' ...
            'Reduce CFL or increase artificial viscosity.'];
        break
    end

    [FPredicted,JPredicted] = fluxAndSource( ...
        predicted,pPredicted,dAdx,cfg.gamma);
    artificialPredicted = artificialDissipation( ...
        predicted,pPredicted,cfg.artificialViscosity, ...
        cfg.dissipationForm);

    % Corrector: backward spatial difference and time averaging.
    Unew = U;
    Unew(:,2:end-1) = 0.5*(U(:,2:end-1) ...
        + predicted(:,2:end-1) ...
        - dt/dx*(FPredicted(:,2:end-1)-FPredicted(:,1:end-2)) ...
        + dt*JPredicted(:,2:end-1) ...
        + artificialPredicted(:,2:end-1));
    Unew = applyBoundaryConditions(Unew,A,cfg);

    [rhoNew,VNew,TNew,pNew] = ...
        conservativeToPrimitive(Unew,A,cfg.gamma);
    if any(~isfinite([rhoNew,VNew,TNew,pNew]),'all') || ...
            any(rhoNew <= 0) || any(TNew <= 0) || any(pNew <= 0)
        stable = false;
        failureMessage = ['Corrector produced a non-physical state. ' ...
            'Reduce CFL or increase artificial viscosity.'];
        break
    end

    residual = sum(abs(Unew-U),'all')/max(sum(abs(U),'all'),eps);
    massFlow = rhoNew.*VNew.*A;
    massFlowVariation = (max(massFlow)-min(massFlow)) ...
        /max(abs(mean(massFlow)),eps);

    residualHistory(iteration) = residual;
    massFlowVariationHistory(iteration) = massFlowVariation;
    timeStepHistory(iteration) = dt;
    pseudoTime = pseudoTime+dt;
    U = Unew;

    if cfg.verbose && (iteration == 1 || ...
            mod(iteration,cfg.displayEvery) == 0)
        fprintf(['%-11s: iteration %6d, update = %.3e, ' ...
            'mass-flow spread = %.3e\n'],cfg.outletType,iteration, ...
            residual,massFlowVariation)
    end

    if iteration >= cfg.minimumIterations && ...
            residual < cfg.convergenceTolerance
        converged = true;
        break
    end
end

if ~stable
    iteration = max(iteration-1,0);
elseif ~converged
    failureMessage = sprintf('Maximum iteration count (%d) reached.', ...
        cfg.maximumIterations);
end

elapsedTime = toc(ticID);
historyLength = max(iteration,1);
residualHistory = residualHistory(1:historyLength);
massFlowVariationHistory = massFlowVariationHistory(1:historyLength);
timeStepHistory = timeStepHistory(1:historyLength);

[rho,V,T,p] = conservativeToPrimitive(U,A,cfg.gamma);
Mach = V./sqrt(T);
massFlow = rho.*V.*A;

result.config = cfg;
result.x = x;
result.area = A;
result.dAdx = dAdx;
result.U = U;
result.rho = rho;
result.velocity = V;
result.temperature = T;
result.pressure = p;
result.Mach = Mach;
result.massFlow = massFlow;
result.converged = converged;
result.stable = stable;
result.failureMessage = failureMessage;
result.iterations = iteration;
result.pseudoTime = pseudoTime;
result.elapsedTime = elapsedTime;
result.finalResidual = residualHistory(end);
result.massFlowVariationPercent = 100*(max(massFlow)-min(massFlow)) ...
    /max(abs(mean(massFlow)),eps);
result.massFlowImbalancePercent = 100*abs(massFlow(end)-massFlow(1)) ...
    /max(abs(massFlow(1)),eps);
result.history.residual = residualHistory;
result.history.massFlowVariation = massFlowVariationHistory;
result.history.timeStep = timeStepHistory;

if strcmp(cfg.outletType,'subsonic-pressure') && stable
    result.shock = measureShock(x,p,rho,T,Mach,dx,cfg.gamma);
else
    result.shock = emptyShockStructure;
end
end

function cfg = completeConfiguration(cfg)
cfg = setDefault(cfg,'gamma',1.4);
cfg = setDefault(cfg,'numberOfNodes',81);
cfg = setDefault(cfg,'CFL',0.5);
cfg = setDefault(cfg,'maximumIterations',20000);
cfg = setDefault(cfg,'minimumIterations',500);
cfg = setDefault(cfg,'convergenceTolerance',1e-8);
cfg = setDefault(cfg,'displayEvery',1000);
cfg = setDefault(cfg,'verbose',true);
cfg = setDefault(cfg,'outletType','supersonic');
cfg.outletType = lower(cfg.outletType);
cfg = setDefault(cfg,'exitPressure',0.6784);
cfg = setDefault(cfg,'artificialViscosity',0);
cfg = setDefault(cfg,'dissipationForm','flux');
cfg.dissipationForm = normalizeDissipationForm(cfg.dissipationForm);
cfg = setDefault(cfg,'initialCondition','isentropic');
cfg.initialCondition = lower(cfg.initialCondition);
end

function validateConfiguration(cfg)
assert(cfg.gamma > 1,'gamma must exceed one.')
assert(cfg.numberOfNodes >= 21 && mod(cfg.numberOfNodes,2) == 1, ...
    'Use an odd numberOfNodes >= 21 so a node lies at the throat.')
assert(cfg.CFL > 0,'CFL must be positive.')
assert(cfg.artificialViscosity >= 0, ...
    'artificialViscosity must be non-negative.')
assert(any(strcmp(cfg.dissipationForm,{'anderson','flux'})), ...
    'dissipationForm must be anderson or flux.')
assert(any(strcmp(cfg.outletType, ...
    {'supersonic','subsonic-pressure'})),'Unknown outletType.')
assert(any(strcmp(cfg.initialCondition, ...
    {'isentropic','shock'})),'Unknown initialCondition.')
if strcmp(cfg.outletType,'subsonic-pressure')
    assert(cfg.exitPressure > 0 && cfg.exitPressure < 1, ...
        'exitPressure must be a pressure ratio between zero and one.')
end
end

function form = normalizeDissipationForm(form)
% Preserve compatibility with names used by the original assignment script.
form = lower(form);
if any(strcmp(form,{'anderson','lecture'}))
    form = 'anderson';
elseif any(strcmp(form,{'flux','conservative'}))
    form = 'flux';
end
end

function [rho,V,T] = initialPrimitiveState(x,A,initialCondition)
rho = ones(size(x));
T = ones(size(x));

region2 = x > 0.5 & x <= 1.5;
rho(region2) = 1-0.366*(x(region2)-0.5);
T(region2) = 1-0.167*(x(region2)-0.5);

if strcmp(initialCondition,'isentropic')
    region3 = x > 1.5;
    rho(region3) = 0.634-0.3879*(x(region3)-1.5);
    T(region3) = 0.833-0.3507*(x(region3)-1.5);
else
    region3 = x > 1.5 & x <= 2.1;
    region4 = x > 2.1;
    rho(region3) = 0.634-0.7020*(x(region3)-1.5);
    T(region3) = 0.833-0.4908*(x(region3)-1.5);
    rho(region4) = 0.5892-0.10228*(x(region4)-2.1);
    T(region4) = 0.93968-0.0622*(x(region4)-2.1);
end

% Anderson's initial condition prescribes a constant mass-flow estimate.
V = 0.59./(rho.*A);
end

function U = primitiveToConservative(rho,V,T,A,gamma)
U = zeros(3,numel(A));
U(1,:) = rho.*A;
U(2,:) = rho.*A.*V;
U(3,:) = rho.*A.*(T/(gamma-1)+gamma*V.^2/2);
end

function [rho,V,T,p] = conservativeToPrimitive(U,A,gamma)
rho = U(1,:)./A;
V = U(2,:)./U(1,:);
T = (gamma-1)*(U(3,:)./U(1,:)-gamma*V.^2/2);
p = rho.*T;
end

function [F,J] = fluxAndSource(U,p,dAdx,gamma)
F = zeros(size(U));
F(1,:) = U(2,:);
F(2,:) = U(2,:).^2./U(1,:) + (gamma-1)/gamma ...
    .* (U(3,:)-gamma*U(2,:).^2./(2*U(1,:)));
% The minus sign in the cubic term follows directly from F3=(E+p)VA.
F(3,:) = gamma*U(2,:).*U(3,:)./U(1,:) ...
    - gamma*(gamma-1)*U(2,:).^3./(2*U(1,:).^2);

J = zeros(size(U));
J(2,:) = p.*dAdx/gamma;
end

function D = artificialDissipation(U,p,Cx,form)
D = zeros(size(U));
if Cx == 0
    return
end

pressureSensor = abs(p(3:end)-2*p(2:end-1)+p(1:end-2)) ...
    ./max(abs(p(3:end))+2*abs(p(2:end-1))+abs(p(1:end-2)),eps);
if strcmp(form,'anderson')
    secondDifference = U(:,3:end)-2*U(:,2:end-1)+U(:,1:end-2);
    D(:,2:end-1) = Cx*repmat(pressureSensor,3,1).*secondDifference;
else
    % Flux-form extension: place Anderson's pressure sensor at
    % faces and take a dissipative-flux difference. This telescopes over
    % the domain and therefore preserves the global conservation property.
    nodalSensor = zeros(size(p));
    nodalSensor(2:end-1) = pressureSensor;
    faceCoefficient = Cx*max(nodalSensor(1:end-1),nodalSensor(2:end));
    eastDissipativeFlux = repmat(faceCoefficient(2:end),3,1) ...
        .*(U(:,3:end)-U(:,2:end-1));
    westDissipativeFlux = repmat(faceCoefficient(1:end-1),3,1) ...
        .*(U(:,2:end-1)-U(:,1:end-2));
    D(:,2:end-1) = eastDissipativeFlux-westDissipativeFlux;
end
end

function U = applyBoundaryConditions(U,A,cfg)
% Subsonic inlet: rho_1=T_1=1; extrapolate the outgoing velocity.
U(1,1) = A(1);
U(2,1) = 2*U(2,2)-U(2,3);
inletVelocity = U(2,1)/U(1,1);
U(3,1) = U(1,1)*(1/(cfg.gamma-1) ...
    + cfg.gamma*inletVelocity^2/2);

if strcmp(cfg.outletType,'supersonic')
    % Every characteristic leaves the domain.
    U(:,end) = 2*U(:,end-1)-U(:,end-2);
else
    % One characteristic enters: extrapolate rho and V, prescribe p_e/p_0.
    U(1,end) = 2*U(1,end-1)-U(1,end-2);
    U(2,end) = 2*U(2,end-1)-U(2,end-2);
    U(3,end) = cfg.exitPressure*A(end)/(cfg.gamma-1) ...
        + cfg.gamma*U(2,end)^2/(2*U(1,end));
end
end

function shock = measureShock(x,p,rho,T,Mach,dx,gamma)
gradientMagnitude = abs(gradient(p,dx));
candidate = x > 1.55 & x < 2.95;
candidateIndices = find(candidate);
[peakGradient,localIndex] = max(gradientMagnitude(candidate));
shockIndex = candidateIndices(localIndex);

% Identify the jump using 20% of the peak |dp/dx|, then sample one node
% outside it. This avoids measuring inside the artificial-viscosity smear.
jumpThreshold = 0.2*peakGradient;
jumpLeft = shockIndex;
while jumpLeft > 2 && gradientMagnitude(jumpLeft-1) >= jumpThreshold
    jumpLeft = jumpLeft-1;
end
jumpRight = shockIndex;
while jumpRight < numel(x)-1 && ...
        gradientMagnitude(jumpRight+1) >= jumpThreshold
    jumpRight = jumpRight+1;
end
leftIndex = max(find(x >= 1.5,1,'first')+1,jumpLeft-1);
rightIndex = min(numel(x)-1,jumpRight+1);

shock.index = shockIndex;
shock.x = x(shockIndex);
shock.leftIndex = leftIndex;
shock.rightIndex = rightIndex;
shock.M1 = Mach(leftIndex);
shock.M2 = Mach(rightIndex);
shock.pressureRatio = p(rightIndex)/p(leftIndex);
shock.densityRatio = rho(rightIndex)/rho(leftIndex);
shock.temperatureRatio = T(rightIndex)/T(leftIndex);
shock.peakPressureGradient = peakGradient;

normal = normalShockRelations(shock.M1,gamma);
shock.normalShockPressureRatio = normal.pressureRatio;
shock.normalShockM2 = normal.M2;

% Full width at half maximum of |dp/dx| gives an objective shock thickness.
threshold = 0.5*peakGradient;
left = shockIndex;
while left > 2 && gradientMagnitude(left-1) >= threshold
    left = left-1;
end
right = shockIndex;
while right < numel(x)-1 && gradientMagnitude(right+1) >= threshold
    right = right+1;
end
shock.thickness = max(dx,(right-left+1)*dx);
shock.thicknessInCells = max(1,right-left+1);
end

function shock = emptyShockStructure
shock = struct('index',NaN,'x',NaN,'leftIndex',NaN, ...
    'rightIndex',NaN,'M1',NaN,'M2',NaN,'pressureRatio',NaN, ...
    'densityRatio',NaN,'temperatureRatio',NaN, ...
    'peakPressureGradient',NaN,'normalShockPressureRatio',NaN, ...
    'normalShockM2',NaN,'thickness',NaN,'thicknessInCells',NaN);
end

function theory = de_laval_theory(x,A,gamma,exitPressure)
%DE_LAVAL_THEORY Isentropic and normal-shock quasi-1D nozzle theory.
%
% theory = de_laval_theory(x,A,gamma)
% theory = de_laval_theory(x,A,gamma,exitPressure)
%
% The first form returns the choked, isentropic subsonic-supersonic
% solution. The second also locates the normal shock that produces the
% requested p_e/p_0 and constructs the downstream subsonic branch.

if nargin < 3 || isempty(gamma)
    gamma = 1.4;
end

throatIndex = find(A == min(A),1,'first');
Mach = nan(size(x));
for i = 1:numel(x)
    if i == throatIndex
        Mach(i) = 1;
    elseif i < throatIndex
        Mach(i) = machFromArea(A(i)/A(throatIndex),gamma,'subsonic');
    else
        Mach(i) = machFromArea(A(i)/A(throatIndex),gamma,'supersonic');
    end
end

isentropic = primitiveFromMach(Mach,A,gamma,1);
theory.isentropic = isentropic;

if nargin < 4 || isempty(exitPressure)
    theory.shock = emptyTheoreticalShock(x);
    return
end

lowerBound = x(throatIndex)+max(1e-4,0.01*(x(2)-x(1)));
upperBound = x(end)-max(1e-4,0.01*(x(2)-x(1)));
objective = @(shockX) exitPressureForShock( ...
    shockX,A(end),gamma)-exitPressure;

try
    fLower = objective(lowerBound);
    fUpper = objective(upperBound);
    if ~isfinite(fLower) || ~isfinite(fUpper) || fLower*fUpper > 0
        theory.shock = emptyTheoreticalShock(x);
        return
    end
    shockX = fzero(objective,[lowerBound,upperBound]);
catch
    theory.shock = emptyTheoreticalShock(x);
    return
end

shockArea = nozzleArea(shockX);
M1 = machFromArea(shockArea,gamma,'supersonic');
normal = normalShockRelations(M1,gamma);
areaStarDownstream = shockArea/areaMachFunction(normal.M2,gamma);
exitAreaRatioDownstream = A(end)/areaStarDownstream;
Mexit = machFromArea(exitAreaRatioDownstream,gamma,'subsonic');
totalPressureRatio = normal.totalPressureRatio;

shockMach = isentropic.Mach;
downstream = x >= shockX;
for i = find(downstream)
    localAreaRatio = A(i)/areaStarDownstream;
    shockMach(i) = machFromArea(localAreaRatio,gamma,'subsonic');
end

shockFlow = primitiveFromMach(shockMach,A,gamma,1);
shockFlow.pressure(downstream) = totalPressureRatio ...
    *(1+(gamma-1)*shockMach(downstream).^2/2) ...
    .^(-gamma/(gamma-1));
shockFlow.temperature(downstream) = 1 ...
    ./(1+(gamma-1)*shockMach(downstream).^2/2);
shockFlow.rho(downstream) = shockFlow.pressure(downstream) ...
    ./shockFlow.temperature(downstream);
shockFlow.velocity(downstream) = shockMach(downstream) ...
    .*sqrt(shockFlow.temperature(downstream));
shockFlow.massFlow = shockFlow.rho.*shockFlow.velocity.*A;

shockFlow.exists = true;
shockFlow.xShock = shockX;
shockFlow.areaShock = shockArea;
shockFlow.M1 = M1;
shockFlow.M2 = normal.M2;
shockFlow.pressureRatio = normal.pressureRatio;
shockFlow.densityRatio = normal.densityRatio;
shockFlow.temperatureRatio = normal.temperatureRatio;
shockFlow.totalPressureRatio = totalPressureRatio;
shockFlow.areaStarDownstream = areaStarDownstream;
shockFlow.exitMach = Mexit;
shockFlow.exitPressure = exitPressureForShock(shockX,A(end),gamma);
theory.shock = shockFlow;
end

function primitive = primitiveFromMach(Mach,A,gamma,totalPressureRatio)
temperature = 1./(1+(gamma-1)*Mach.^2/2);
pressure = totalPressureRatio*temperature.^(gamma/(gamma-1));
rho = pressure./temperature;
velocity = Mach.*sqrt(temperature);

primitive.Mach = Mach;
primitive.rho = rho;
primitive.velocity = velocity;
primitive.temperature = temperature;
primitive.pressure = pressure;
primitive.massFlow = rho.*velocity.*A;
end

function areaRatio = areaMachFunction(Mach,gamma)
areaRatio = (1./Mach).*(2/(gamma+1) ...
    .*(1+(gamma-1)*Mach.^2/2)) ...
    .^((gamma+1)/(2*(gamma-1)));
end

function Mach = machFromArea(areaRatio,gamma,branch)
if abs(areaRatio-1) < 1e-11
    Mach = 1;
    return
end

equation = @(M) areaMachFunction(M,gamma)-areaRatio;
if strcmp(branch,'subsonic')
    Mach = fzero(equation,[1e-7,1-1e-8]);
else
    Mach = fzero(equation,[1+1e-8,12]);
end
end

function exitPressure = exitPressureForShock(shockX,exitArea,gamma)
shockArea = nozzleArea(shockX);
M1 = machFromArea(shockArea,gamma,'supersonic');
normal = normalShockRelations(M1,gamma);
areaStarDownstream = shockArea/areaMachFunction(normal.M2,gamma);
exitMach = machFromArea(exitArea/areaStarDownstream,gamma,'subsonic');
exitPressure = normal.totalPressureRatio ...
    *(1+(gamma-1)*exitMach^2/2)^(-gamma/(gamma-1));
end

function A = nozzleArea(x)
A = 1+2.2*(x-1.5).^2;
end

function normal = normalShockRelations(M1,gamma)
if ~isfinite(M1) || M1 <= 1
    normal.pressureRatio = NaN;
    normal.densityRatio = NaN;
    normal.temperatureRatio = NaN;
    normal.M2 = NaN;
    normal.totalPressureRatio = NaN;
    return
end
normal.pressureRatio = 1+2*gamma/(gamma+1)*(M1^2-1);
normal.densityRatio = (gamma+1)*M1^2/((gamma-1)*M1^2+2);
normal.temperatureRatio = normal.pressureRatio/normal.densityRatio;
normal.M2 = sqrt((1+(gamma-1)*M1^2/2) ...
    /(gamma*M1^2-(gamma-1)/2));
normal.totalPressureRatio = ...
    ((gamma+1)*M1^2/((gamma-1)*M1^2+2))^(gamma/(gamma-1)) ...
    *((gamma+1)/(2*gamma*M1^2-(gamma-1)))^(1/(gamma-1));
end

function shock = emptyTheoreticalShock(x)
nanArray = nan(size(x));
shock = struct('exists',false,'xShock',NaN,'areaShock',NaN, ...
    'M1',NaN,'M2',NaN,'pressureRatio',NaN,'densityRatio',NaN, ...
    'temperatureRatio',NaN,'totalPressureRatio',NaN, ...
    'areaStarDownstream',NaN,'exitMach',NaN,'exitPressure',NaN, ...
    'Mach',nanArray,'rho',nanArray,'velocity',nanArray, ...
    'temperature',nanArray,'pressure',nanArray,'massFlow',nanArray);
end
