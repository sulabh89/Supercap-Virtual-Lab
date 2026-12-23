function report=Run_All_Validation(fileA,fileB,outdir)
% Run the complete release. No experimental inputs: synthetic tests only.
% With both inputs: additionally reproduce both physical studies.
% SPDX-License-Identifier: MIT
if nargin<1,fileA='';end
if nargin<2,fileB='';end
if nargin<3,outdir='generated';end
assert((strlength(string(fileA))==0)==(strlength(string(fileB))==0),'Supply both experimental files or neither');
if ~isfolder(outdir),mkdir(outdir);end
addpath(fullfile(fileparts(mfilename('fullpath')),'matlab_helpers'));
test_extended_models;test_compact_data;
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);
assert(isequal(persistence_prior([1;2;8;5],[1;1;0;1]),[1;1;2;2]));
demo=Run_Custom_Experiment(fullfile(root,'data','custom_demo.csv'),.6,fullfile(outdir,'custom'));
assert(height(demo.metrics)==4&&all(isfinite(demo.metrics.KF_RMSE_V)));
report.baseline=verify_rls_results(fileA,fullfile(outdir,'baseline'));
report.pulse=Pulse_Relaxation_Validation(fullfile(outdir,'pulse'));
if strlength(string(fileA))>0
    if strcmp(char(fileA),fullfile(root,'data','experiment_A_200ms.csv')) && strcmp(char(fileB),fullfile(root,'data','experiment_B_200ms.csv'))
        report.orderStudy=Run_Order_Study();
        assert(height(report.orderStudy.candidates)==46);
        assert(all(isfinite(report.orderStudy.metrics.B_V)));
        assert(min(report.orderStudy.removal.max_change_V)<1e-4);
    end
    report.cross=Independent_Bidirectional_Validation(fileA,fileB,fullfile(outdir,'cross_record'));
    if strcmp(char(fileA),fullfile(root,'data','experiment_A_200ms.csv')) && ...
            strcmp(char(fileB),fullfile(root,'data','experiment_B_200ms.csv'))
        report.physical=Run_Real_Experiments();
    else
        report.physical=Paper_Validation(fileA,fileB,fullfile(outdir,'physical'));
    end
    report.drift=report.physical.drift;
    z=report.physical.comparison;
    assert(abs(z.A_persistence_V(1)-1.03748764)<1e-6&&abs(z.B_persistence_V(1)-.36854928)<1e-6);
    assert(max(abs(z.A_corrected_V-[1.50501;1.50260;1.54435;1.36956]))<.025);
end
save(fullfile(outdir,'validation_summary.mat'),'report');
end
