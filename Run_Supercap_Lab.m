function report = Run_Supercap_Lab(mode)
% Run from the repository root with base MATLAB. No extra toolboxes.
% Run_Supercap_Lab            - paper examples, auto-detects laboratory CSVs
% Run_Supercap_Lab('all')     - extended numerical benchmark and assertions
% Run_Supercap_Lab('synthetic') - synthetic example even if lab data exist
% SPDX-License-Identifier: MIT
if nargin<1,mode='paper';end
mode=char(mode);
assert(any(strcmp(mode,{'paper','all','synthetic'})), ...
    'Mode must be paper, all, or synthetic.');
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'),fullfile(root,'src','matlab_helpers'));
outdir=fullfile(root,'generated');if ~isfolder(outdir),mkdir(outdir);end
if strcmp(mode,'synthetic')
    fileA='';fileB='';
else
    [fileA,fileB]=locate_records(root);
end
if strcmp(mode,'paper') && isempty(fileA)
    error('A and B are required for paper mode. Use Run_Supercap_Lab(''synthetic'') for simulation only.');
end
if strcmp(mode,'all')
    if isempty(fileA), fprintf('Synthetic verification only. No real A/B inputs installed.\n'); end
    report=Run_All_Validation(fileA,fileB,outdir);
else
    % Public example uses exactly the reference assumptions in the manuscript.
    report.synthetic=Experiment_Main('',fullfile(outdir,'synthetic'),false);
    if strcmp(mode,'paper') && contains(fileA,'_200ms.csv')
        report.physical=Run_Real_Experiments();
    elseif ~isempty(fileA)
        report.physical=Paper_Validation(fileA,fileB,fullfile(outdir,'physical'));
    else
        fprintf('Synthetic example only. No experimental records used in this mode.\n');
    end
    save(fullfile(outdir,[mode '_summary.mat']),'report');
end
fprintf('Results: %s\n',outdir);
end

function [a,b]=locate_records(root)
d=fullfile(root,'data');
% Prefer compact processed records where both members of the pair exist.
pa=fullfile(d,'experiment_A_200ms.csv');pb=fullfile(d,'experiment_B_200ms.csv');
ra=fullfile(d,'experiment_A.csv');rb=fullfile(d,'experiment_B.csv');
if isfile(pa)&&isfile(pb)
    a=pa;b=pb;
elseif isfile(ra)&&isfile(rb)
    a=ra;b=rb;
elseif isfile(pa)||isfile(pb)||isfile(ra)||isfile(rb)
    error('Both records A and B are required. See data/README.md for the filenames.');
else
    a='';b='';
end
end
