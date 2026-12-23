function r=verify_rls_results(csvFile,out)
% Compare MATLAB execution to archived deterministic numerical targets.
% With no argument, verify synthetic benchmark only.
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src','matlab_helpers'));
if nargin<1,csvFile='';end
oldVisibility=get(groot,'DefaultFigureVisible');set(groot,'DefaultFigureVisible','off');
cleanup=onCleanup(@()set(groot,'DefaultFigureVisible',oldVisibility)); %#ok<NASGU>
test_simulator;test_preprocessing;test_rls;test_kalman;
if nargin<2||isempty(out),out=tempname;end
if ~isfolder(out),mkdir(out);end
r=Experiment_Main(csvFile,out);
s=readtable(fullfile(root,'results','synthetic_metrics.csv'));
g=struct2table(r.synthetic_metrics);
for c={'rmse','slow_clean_test_rmse','fast_clean_test_rmse','slow_noisy_test_rmse','fast_noisy_test_rmse'}
    name=c{1};assert(max(abs(s.(name)-g.(name)))<1e-6,'Synthetic targets disagree');
end
assert(r.best.order==3&&r.synthetic_soe_rmse_pp<1e-5);
compare_table(root,'kf_synthetic_metrics.csv',r.kalman.synthetic,{'q_v2_per_s','openloop_clean_rmse','kf_prior_clean_rmse','kf_posterior_clean_rmse','kf_soe_rmse_pp','kf_trials_improve_soe'},1e-5);
compare_table(root,'kf_synthetic_trials.csv',r.kalman.trials,{'openloop_v_rmse','kf_prior_v_rmse','kf_posterior_v_rmse','kf_soe_rmse_pp'},1e-5);
kt=readtable(fullfile(root,'results','kf_tuning.csv'),'TextType','string');
if strlength(string(csvFile))==0,kt=kt(~startsWith(kt.dataset,"Physical"),:);end
got=r.kalman.tuning;
assert(isequal(kt.dataset,got.dataset)&&isequal(kt.order,got.order)&&isequal(kt.sigma_v,got.sigma_v));
assert(max(abs(kt.q_v2_per_s-got.q_v2_per_s))<1e-10);
assert(max(abs(kt.calibration_prior_rmse-got.calibration_prior_rmse))<1e-4);
assert(isequal(strcmpi(string(kt.selected),"true")|strcmp(string(kt.selected),"1"),got.selected));
% New reproducible stress and identifiability targets.
compare_table(root,'synthetic_stress_metrics.csv',r.stress.synthetic,{'balanced_clean_rmse','balanced_observed_rmse','slow_soe_rmse_pp','slow_energy_rmse_Wh'},1e-5);
uq=readtable(fullfile(root,'results','parameter_uncertainty.csv'),'TextType','string');
if strlength(string(csvFile))==0,uq=uq(uq.dataset=="Synthetic 0.1 V noise",:);end
got=r.stress.uncertainty;
assert(isequal(uq.dataset,got.dataset)&&isequal(uq.parameter,got.parameter));
assert(max(abs(uq.condition_number-got.condition_number))<1e-3);
assert(max(abs(uq.p025-got.p025))<2e-3&&max(abs(uq.p975-got.p975))<2e-3);
% Public fixture is synthetic, not a substitute for the physical evidence.
q=read_supercap_experiment(fullfile(root,'data','synthetic_telemetry_demo.csv'),.2);
assert(q.raw_rows>1000&&sum(q.mask)>500);
demo=ground_truth_3RC_voltage(q.i,q.dt,r.reference,q.v(1),'terminal');
assert(sqrt(mean((demo.v(q.mask)-q.v(q.mask)).^2))<1e-6);
if strlength(string(csvFile))>0
    compare_table(root,'kf_experimental_metrics.csv',r.kalman.physical,{'q_v2_per_s','persistence_rmse','openloop_rmse','kf_prior_rmse','kf_posterior_rmse','mean_nis'},1e-4);
    compare_table(root,'kf_prefix_metrics.csv',r.kalman.prefix,{'q_v2_per_s','persistence_rmse','openloop_rmse','kf_prior_rmse'},1e-4);
    e=r.experiment;assert(e.record.raw_rows==638525);
    assert(abs(e.domain.split_time_s-326.6)<1e-8);
    assert(e.domain.calibration_n==1624&&e.domain.validation_n==1077&&e.domain.full_n==2701);
    assert(e.best.order==1);
    compare_table(root,'experimental_prefix_validation.csv',r.stress.prefix,{'n','rmse','mae','bias','selected_order'},1e-4);
    compare_table(root,'experimental_preprocessing_sensitivity.csv',r.stress.preprocessing,{'n','rmse','mae','bias','selected_order'},1e-4);
    compare_table(root,'experimental_condition_metrics.csv',r.stress.conditions,{'rmse','mae','bias','max_error'},1e-4);
    compare_table(root,'experimental_sampling_audit.csv',r.stress.timing,{'records','median_spacing_ms','p95_spacing_ms','fraction_spacing_le_nominal_fast_tau'},1e-4);
    s=readtable(fullfile(root,'results','experimental_voltage_metrics.csv'),'TextType','string');
    g=e.voltage_metrics;
    assert(isequal(s.model,g.model)&&isequal(s.phase,g.phase)&&isequal(s.n,g.n));
    for c={'rmse','mae','bias','max_error','nrmse'}
        name=c{1};assert(max(abs(s.(name)-g.(name)))<1e-5,'Experimental voltage targets disagree');
    end
    s=readtable(fullfile(root,'results','experimental_soe_metrics.csv'),'TextType','string');
    g=e.soe_metrics;assert(isequal(s.model,g.model)&&isequal(s.n,g.n));
    assert(max(abs(s.rmse-g.rmse_pp))<1e-5&&max(abs(s.mae-g.mae_pp))<1e-5);
end
fprintf('Deterministic numerical targets verified; output: %s\n',out);
end

function compare_table(root,file,got,columns,tol)
ref=readtable(fullfile(root,'results',file),'TextType','string');
assert(height(ref)==height(got),'Different result row count: %s',file);
for j=1:numel(columns),name=columns{j};assert(max(abs(ref.(name)-got.(name)))<tol,'Target mismatch: %s / %s',file,name);end
end
