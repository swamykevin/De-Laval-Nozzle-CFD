function tests = test_De_Laval_Nozzle_Flow
% Regression tests for the baseline isentropic and normal-shock cases.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(repositoryRoot)

settings.numberOfNodes = 61;
settings.CFL = 0.5;
settings.maximumIterations = 12000;
settings.minimumIterations = 200;
settings.convergenceTolerance = 1e-6;
settings.verbose = false;
settings.runParameterSweeps = false;
settings.makePlots = false;
settings.saveResults = false;
settings.dissipationForm = 'flux';

testCase.TestData.results = De_Laval_Nozzle_Flow(settings);
end

function testIsentropicCase(testCase)
r = testCase.TestData.results;

verifyTrue(testCase,r.isentropic.stable,r.isentropic.failureMessage)
verifyTrue(testCase,r.isentropic.converged,r.isentropic.failureMessage)
verifyLessThan(testCase,abs(r.isentropic.Mach(end)-3.3589680930),0.06)
verifyLessThan(testCase,r.isentropicMachL2ErrorPercent,2.0)
verifyLessThan(testCase,r.isentropic.massFlowImbalancePercent,0.5)
end

function testShockCase(testCase)
r = testCase.TestData.results;

verifyTrue(testCase,r.shock.stable,r.shock.failureMessage)
verifyTrue(testCase,r.shock.converged,r.shock.failureMessage)
verifyLessThan(testCase,abs(r.shock.shock.x-2.0993305761),0.08)
verifyLessThan(testCase,r.shock.massFlowImbalancePercent,0.5)
verifyEqual(testCase,r.shock.pressure(end),0.6784,'AbsTol',1e-10)
end

function testAnalyticalShockReference(testCase)
theory = testCase.TestData.results.shockTheory.shock;

verifyTrue(testCase,theory.exists)
verifyEqual(testCase,theory.xShock,2.0993305761,'AbsTol',1e-8)
verifyEqual(testCase,theory.M1,2.0700057511,'AbsTol',1e-8)
verifyEqual(testCase,theory.M2,0.5658894663,'AbsTol',1e-8)
verifyEqual(testCase,theory.pressureRatio,4.8324111111,'AbsTol',1e-8)
verifyEqual(testCase,theory.exitMach,0.1430758192,'AbsTol',1e-8)
end

