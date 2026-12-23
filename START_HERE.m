% Supercap Virtual Lab 1.4.3
% Click Run. The two laboratory measurements are required for this script.
% DEMO_ONLY.m is the independent synthetic CSV example.
rootFolder = fileparts(mfilename('fullpath'));
addpath(rootFolder,'-begin');
report = Run_Real_Experiments();
fprintf('\nStarting the separate synthetic reference example...\n');
syntheticReport = Run_Supercap_Lab('synthetic');
fprintf('\nCOMPLETE: real A and B, then synthetic reference.\n');
