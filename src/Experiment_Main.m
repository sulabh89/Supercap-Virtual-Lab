function results=Experiment_Main(csvFile,outdir,runStress)
% MATLAB-only synthetic RLS/KF benchmark and optional single-record physical test.
% Experiment_Main
% Experiment_Main('data/experiment.csv','generated')
% Synthetic: fixed-pole RLS over two independent excitation records.
% Physical: identify with first 60% of time intervals, freeze estimates,
% continuously replay the same measured current and score final 40% only.
% SPDX-License-Identifier: MIT
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src','matlab_helpers'));
if nargin<1,csvFile='';end
if nargin<3,runStress=true;end
if nargin<2||isempty(outdir),outdir=fullfile(root,'generated');end
assert(ischar(csvFile)||(isstring(csvFile)&&isscalar(csvFile)),'Supply one CSV path or empty input');
if ~exist(outdir,'dir'),mkdir(outdir);end
% Nominal R,C products, retaining author branch labels in the reference.
p=[17.6 .031 .0197 (.0197*.141) .905 (.905*266.6) 5.78e-4 (5.78e-4*99996)];
[tauDict,ord]=sort(p(4:2:end));R=p(3:2:end);realPrior=[p(1:2),R(ord)];
dt=.2;duration=[20 2 4 2 12 10 20 10 25 40 30 40 70 100 100 300 100 650 300];
power=1000*[0 20 0 -20 0 10 0 -10 0 6 0 -6 0 2 -2 0 1.5 0 -.5];
[t,P]=profile(duration,power,dt);s=power_to_current_profile_3RC(P,dt,p,320);
r=record(s,dt);
dtfast=.0005;fduration=[.020 .020 .015 .020 .025 .040 .020 .030 .050];
fpower=1000*[0 12 0 -12 0 18 0 -18 0];
[tf,Pf]=profile(fduration,fpower,dtfast);fs=power_to_current_profile_3RC(Pf,dtfast,p,320);
rf=record(fs,dtfast);
[fits,best]=identify_RC_models_from_3RC_data([r rf],tauDict,'bic',[20 .05 .05 .05 .05]);
% Independent synthetic changed-amplitude/polarity tests, no refit.
[~,Pt]=profile(duration,variant(power),dt);test=power_to_current_profile_3RC(Pt,dt,p,320);
[~,Pft]=profile(fduration,variant(fpower),dtfast);ftest=power_to_current_profile_3RC(Pft,dtfast,p,320);
% Identical archived seeded Gaussian perturbations for reproducibility.
eSlow=readmatrix(fullfile(root,'data','synthetic_noise_slow.csv'));
eFast=readmatrix(fullfile(root,'data','synthetic_noise_fast.csv'));
assert(numel(eSlow)==numel(test.v)&&numel(eFast)==numel(ftest.v));
vn=test.v+eSlow(:);vfn=ftest.v+eFast(:);
for k=1:numel(fits)
    a=ground_truth_3RC_voltage(test.i,dt,fits(k).p,test.v(1),'terminal');
    b=ground_truth_3RC_voltage(test.i,dt,fits(k).p,vn(1),'terminal');
    c=ground_truth_3RC_voltage(ftest.i,dtfast,fits(k).p,ftest.v(1),'terminal');
    d=ground_truth_3RC_voltage(ftest.i,dtfast,fits(k).p,vfn(1),'terminal');
    metrics(k)=struct('order',fits(k).order,'rmse',fits(k).rmse,'mae',fits(k).mae,...
      'aic',fits(k).aic,'bic',fits(k).bic,...
      'slow_clean_test_rmse',sqrt(mean((a.v(2:end)-test.v(2:end)).^2)),...
      'fast_clean_test_rmse',sqrt(mean((c.v(2:end)-ftest.v(2:end)).^2)),...
      'slow_noisy_test_rmse',sqrt(mean((b.v(2:end)-vn(2:end)).^2)),...
      'fast_noisy_test_rmse',sqrt(mean((d.v(2:end)-vfn(2:end)).^2))); %#ok<AGROW>
end
z=ground_truth_3RC_voltage(s.i,dt,fits(4).p,s.v(1),'terminal');
results=struct('reference',p,'tau_dictionary',tauDict,'fits',fits,'best',best,'t',t,...
    'synthetic',s,'fast_t',tf,'fast_synthetic',fs,'synthetic_metrics',metrics,...
    'synthetic_soe_rmse_pp',sqrt(mean((z.soe_pct-s.soe_pct).^2)));
disp(struct2table(metrics));disp(best);
writetable(struct2table(metrics),fullfile(outdir,'synthetic_metrics.csv'));
write_parameters(fits,fullfile(outdir,'synthetic_rls_parameters.csv'));
save(fullfile(outdir,'experiment_ground_truth_3RC_data.mat'),'t','s','tf','fs','p');
save(fullfile(outdir,'identified_RC_models_from_3RC.mat'),'fits','best','metrics');
plot_synthetic(t,P,s,tf,fs,fits,z,outdir);
if strlength(string(csvFile))>0
    q=read_supercap_experiment(csvFile,dt);
    results.experiment=run_experiment(q,p,tauDict,realPrior,outdir);
end
if isfield(results,'experiment'),e=results.experiment;else,e=[];end
results.kalman=KF_Validation(s,fs,test,ftest,fits,e,outdir);
if runStress,results.stress=Stress_Validation(csvFile,outdir);end
save(fullfile(outdir,'results.mat'),'results');
end

function r=record(s,dt)
r=struct('i',s.i,'v',s.v,'dt',dt,'mask',[false;true(numel(s.v)-1,1)]);
end
function power=variant(power)
sel=mod(0:numel(power)-1,3)==0;original=power;power=.82*power;power(sel)=-.74*original(sel);
end
function [t,P]=profile(duration,power,dt)
n=round(sum(duration)/dt);t=(0:n)'*dt;ends=round(cumsum(duration)/dt);P=zeros(size(t));
for k=1:numel(t),j=find((k-1)<ends,1);if isempty(j),j=numel(power);end;P(k)=power(j);end
end

function e=run_experiment(q,p,tauDict,prior,outdir)
n=numel(q.t);cut=floor(.6*(n-1))+1;cal=q.mask & ((1:n)'<=cut);val=q.mask & ((1:n)'>cut);
assert(any(cal)&&any(val),'Insufficient calibration or validation observations');
train=q;train.mask=cal;
% RLS accesses calibration voltage only. The held-out rows are never updated.
[fits,best]=identify_RC_models_from_3RC_data(train,tauDict,'bic',prior);
nominal=ground_truth_3RC_voltage(q.i,q.dt,p,q.v(1),'terminal');
rows=cell(1,0);soeRows=cell(1,0);sims=cell(5,1);phase={'calibration','validation','full'};masks={cal,val,q.mask};
for k=1:5
    if k<=4,pk=fits(k).p;model=string(k-1)+"-RC RLS";else,pk=p;model="Nominal 3-RC";end
    sims{k}=ground_truth_3RC_voltage(q.i,q.dt,pk,q.v(1),'terminal');
    for j=1:3
        v=voltage_metrics(q.v,sims{k}.v,masks{j});
        rows{end+1}=struct('model',model,'phase',string(phase{j}),'n',v.n,'rmse',v.rmse,... 
            'mae',v.mae,'bias',v.bias,'max_error',v.max_error,'nrmse',v.nrmse); %#ok<AGROW>
    end
    qv=q;qv.mask=val;es=reconstruct_soe(qv,pk);
    soeRows{k}=struct('model',model,'n',es.n,'rmse_pp',es.rmse_pp,'mae_pp',es.mae_pp,'bias_pp',es.bias_pp); %#ok<AGROW>
end
qv=q;qv.mask=val;es3=reconstruct_soe(qv,fits(4).p);esNom=reconstruct_soe(qv,p);
voltageTable=struct2table([rows{:}]);soeTable=struct2table([soeRows{:}]);
writetable(voltageTable,fullfile(outdir,'experimental_voltage_metrics.csv'));
writetable(soeTable,fullfile(outdir,'experimental_soe_metrics.csv'));
write_parameters(fits,fullfile(outdir,'experimental_rls_parameters.csv'));
domain=struct('calibration_n',sum(cal),'validation_n',sum(val),'full_n',sum(q.mask),...
    'split_time_s',q.t(cut),'current_over_limit_total',sum(q.mask&abs(q.i)>120),...
    'current_over_limit_validation',sum(val&abs(q.i)>120),...
    'observed_vc_below20_validation',sum(val&es3.vc_observed<20),...
    'simulated_vc_below20_validation',sum(val&sims{4}.vc<20));
writetable(struct2table(domain),fullfile(outdir,'experimental_domain_checks.csv'));
e=struct('record',q,'calibration_mask',cal,'validation_mask',val,'fits',fits,'best',best,...
    'nominal',nominal,'calibrated3',sims{4},'voltage_metrics',voltageTable,'soe_metrics',soeTable,...
    'domain',domain,'soe3',es3,'soeNominal',esNom);
plot_experiment(q,nominal,sims{4},es3,q.t(cut),outdir);
disp(voltageTable);disp(soeTable);disp(domain);
end

function write_parameters(fits,path)
x=NaN(numel(fits),9);
for k=1:numel(fits),x(k,1)=fits(k).order;x(k,2:1+numel(fits(k).p))=fits(k).p;end
names={'order','C_F','Rs_ohm','R1_ohm','tau1_s','R2_ohm','tau2_s','R3_ohm','tau3_s'};
writetable(array2table(x,'VariableNames',names),path);
end

function plot_synthetic(t,P,s,tf,fs,fits,z,outdir)
fig=figure('Name','Synthetic RLS benchmark','Color','w','Position',[100 100 850 1050]);
tiledlayout(5,1,'TileSpacing','compact','Padding','compact');
nexttile;stairs(t,P/1000,'--');hold on;stairs(t,s.power/1000);ylabel('Power (kW)');title('(a) Synthetic DC power');legend('Command','Delivered','Location','best');grid on
nexttile;stairs(t,s.i);ylabel('Current (A)');title('(b) Generated current');grid on
nexttile;plot(t,s.v,'k','LineWidth',1.7);hold on;
for k=1:4,a=ground_truth_3RC_voltage(s.i,.2,fits(k).p,s.v(1),'terminal');plot(t,a.v,'--');end
ylabel('Voltage (V)');title('(c) Slow voltage: RLS identification');xlabel('Time (s)');legend('Reference','0-RC','1-RC','2-RC','3-RC','Location','best');grid on
nexttile;plot(tf*1000,fs.v,'k','LineWidth',1.7);hold on;
for k=1:4,a=ground_truth_3RC_voltage(fs.i,.0005,fits(k).p,fs.v(1),'terminal');plot(tf*1000,a.v,'--');end
ylabel('Voltage (V)');xlabel('Time (ms)');title('(d) Fast-pulse voltage: RLS identification');grid on
nexttile;plot(t,s.soe_pct,'k',t,z.soe_pct,'--');ylabel('SoE (%)');xlabel('Time (s)');title('(e) Main-capacitor state of energy');legend('Reference','3-RC RLS','Location','best');grid on
saveplot(fig,outdir,'synthetic');
end

function plot_experiment(q,nominal,z,es,split,outdir)
t=q.t;fig=figure('Name','Independent experimental replay','Color','w','Position',[100 100 850 1050]);
tiledlayout(5,1,'TileSpacing','compact','Padding','compact');
a=nexttile;plot(t,q.grid/1000,t,22*q.cmd,'--');ylabel('Power (kW)');title('(a) Grid power and controller reference');legend('Measured grid','Reference (22 kW base)','Location','best');mark_split(a,split);
a=nexttile;plot(t,q.i);ylabel('Current (A)');yline(120,':');yline(-120,':');title('(b) Reconstructed measured current');mark_split(a,split);
observed=q.v;observed(~q.joint)=NaN;
a=nexttile;plot(t,observed,'k','LineWidth',1.6);hold on;plot(t,nominal.v,'--','Color',[.83 .37 0]);plot(t,z.v,'--','Color',[0 .45 .70]);ylabel('Voltage (V)');title('(c) Measured and simulated terminal voltage');legend('Measured','Nominal 3-RC','RLS 3-RC','Location','best');mark_split(a,split);
a=nexttile;plot(t,nominal.v-observed,'--','Color',[.83 .37 0]);hold on;plot(t,z.v-observed,'Color',[0 .45 .70]);yline(0,':');ylabel('Error (V)');title('(d) Terminal-voltage prediction error');legend('Nominal','RLS','Location','best');mark_split(a,split);
eo=es.observed;eo(~q.joint|es.vc_observed<0)=NaN;
a=nexttile;plot(t,eo,'k',t,es.predicted,'--');ylabel('SoE (%)');xlabel('Time (s)');title('(e) Main-capacitor state of energy');legend('Voltage-derived estimate','RLS 3-RC propagated','Location','best');mark_split(a,split);
saveplot(fig,outdir,'experiment');
end
function mark_split(a,split)
grid(a,'on');xline(a,split,':','Calibration | validation','HandleVisibility','off','LabelVerticalAlignment','bottom');
end
function saveplot(fig,outdir,name)
savefig(fig,fullfile(outdir,[name '.fig']));
exportgraphics(fig,fullfile(outdir,[name '.pdf']),'ContentType','vector');
exportgraphics(fig,fullfile(outdir,[name '.png']),'Resolution',600);
end
