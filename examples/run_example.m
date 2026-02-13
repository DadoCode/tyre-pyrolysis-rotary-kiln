% Simple Example - Tyre Pyrolysis Models
% Run both benchmark and susceptor models

clear; clc; close all;

fprintf('==============================================\n');
fprintf('  TYRE PYROLYSIS ROTARY KILN MODELS\n');
fprintf('==============================================\n\n');

%% Example 1: Run Benchmark Model
fprintf('Running benchmark model...\n');
cd ../src
run('Benchmark.m');
cd ../examples
fprintf('Benchmark complete!\n\n');

pause(2);

%% Example 2: Run Susceptor Model  
fprintf('Running susceptor model...\n');
cd ../src
run('SusceptorModel.m');
cd ../examples
fprintf('Susceptor complete!\n\n');

fprintf('==============================================\n');
fprintf('  ALL MODELS COMPLETED SUCCESSFULLY\n');
fprintf('==============================================\n');
fprintf('Check the figures for results.\n\n');
