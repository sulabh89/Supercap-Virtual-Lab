% Supercap Virtual Lab | Open this script in MATLAB and click Run.
% The quick demo uses a synthetic CSV. Use the commands below for other tasks.
rootFolder = fileparts(mfilename('fullpath'));
addpath(rootFolder);
report = Run_Custom_Experiment(fullfile(rootFolder,'data','custom_demo.csv'), ...
    0.60, fullfile(rootFolder,'generated','demo'));
fprintf('\nNext steps in the Command Window\n');
fprintf('  Run_Custom_Experiment      Choose your own CSV\n');
fprintf('  Run_Supercap_Lab           Reproduce the paper examples\n');
fprintf('  Run_Supercap_Lab(''all'')    Run the verification suite\n');
