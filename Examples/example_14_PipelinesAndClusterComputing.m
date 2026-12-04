%% example_14_PipelinesAndClusterComputing

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Section 3.5: Pipelines and Cluster Computing Scripts
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Preliminaries
% Use the STL1 model from example_1_CreateSSITModels, FSP solutions from 
% example_04_SolveSSITModels_FSP, data loaded in 
% example_09_LoadingandFittingData_DataLoading, and MLE computed in
% example_10_LoadingandFittingData_MLE
%clear
%close all
addpath(genpath('../src'));

% example_01_CreateSSITModels  
% example_04_SolveSSITModels_FSP
% example_09_LoadingandFittingData_DataLoading
% example_10_LoadingandFittingData_MLE
% example_11_LoadingandFittingData_MH

%% Load model fitted using Metropolis-Hastings:
load('ExampleSaveFiles/example_11_LoadingandFittingData_MH.mat')

% View summary of 4-state STL1 model:
STL1_4state.summarizeModel

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Running SSIT Pipelines Outside of Matlab
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Make a copy of our 4-state STL1 model:
STL1_4state_pipe = STL1_4state;

% Save model for later use:
saveFile = 'ExampleSaveFiles/generatedModel.mat';
save(saveFile,"STL1_4state_pipe")

%% Call Pipeline to Fit Model
% Specify pipeline to apply to model and arguments
% ("../src/exampleData/examplePipelines/fittingPipelineExample.m") 
Pipeline = 'fittingPipelineExample';
pipelineArgs.maxIter = 1000;
pipelineArgs.display = 'final';
pipelineArgs.makePlot = false;

SSIT(saveFile,'STL1_4state_pipe',[],Pipeline,pipelineArgs,saveFile);

%% Get command to run job in background
% Generate the command to run from terminal:
cmd = SSIT.generateCommandLinePipeline(saveFile,'STL1_4state_pipe',...
    Pipeline,pipelineArgs=pipelineArgs,saveFileOut=saveFile)

%% Run that command from matlab:
system(cmd);

%% Run on cluster
% Note: This is set up for a specific cluster that uses sbatch. To run on
% another cluster, change the argument 'clusterPrefix' 
% Generate the command to run from terminal:
cmd = SSIT.generateCommandLinePipeline(saveFile,'STL1_4state_pipe',...
    Pipeline,pipelineArgs=pipelineArgs,saveFileOut=saveFile,...
    runOnCluster=true,runNow=false)

% Run it directly:
cmd = SSIT.generateCommandLinePipeline(saveFile,'STL1_4state_pipe',...
    Pipeline,pipelineArgs=pipelineArgs,saveFileOut=saveFile, ...
    runOnCluster=true,runNow=true)