function report=Paper_Validation(fileA,fileB,outdir)
% Main manuscript physical example. Fit/choose on A only; independent B.
% One-step KF uses previous measured voltages, not same-sample voltage.
% The corrected nonlinear fit is a separate ablation study.
% SPDX-License-Identifier: MIT
if nargin<3,outdir='generated_physical';end
if ~isfolder(outdir),mkdir(outdir);end
addpath(fullfile(fileparts(mfilename('fullpath')),'matlab_helpers'));
a=read_supercap_experiment(fileA,.2);b=read_supercap_experiment(fileB,.2);
assert(a.raw_rows==638525&&b.raw_rows==1411244,'Use the documented A and B records in order.');
idx=(1:numel(a.t))';cut=floor(.6*(numel(a.t)-1))+1;cal=a.mask&idx<=cut;val=a.mask&idx>cut;
assert(sum(cal)==1624&&sum(val)==1077&&sum(b.mask)==6071,'Different experimental preprocessing or records.');
p=[17.6 .031 .0197 .0197*.141 .905 .905*266.6 .000578 .000578*99996];
[tau,ix]=sort(p(4:2:end));R=p(3:2:end);train=a;train.mask=cal;
[fits,best]=identify_RC_models_from_3RC_data(train,tau,'bic',[p(1:2),R(ix)]);
qgrid=[0 1e-4 1e-3 .01 .1 1 10 100];rows=cell(1,0);
for k=1:4
    pk=fits(k).p;score=Inf;q=0;
    for qt=qgrid
        h=kalman_filter_RC(a.i(1:cut),a.v(1:cut),a.dt,pk,cal(1:cut),qt,1,1,5);
        e=rmse(h.prior,a.v(1:cut),cal(1:cut));
        if e<score,score=e;q=qt;end
    end
    ua=ground_truth_3RC_voltage(a.i,a.dt,pk,a.v(1),'terminal');
    ub=ground_truth_3RC_voltage(b.i,b.dt,pk,b.v(1),'terminal');
    ka=kalman_filter_RC(a.i,a.v,a.dt,pk,a.mask,q,1,1,5);
    kb=kalman_filter_RC(b.i,b.v,b.dt,pk,b.mask,q,1,1,5);
    rows{k}=struct('order',k-1,'q_v2_per_s',q,...
      'A_open_loop_RMSE_V',rmse(ua.v,a.v,val),'B_open_loop_RMSE_V',rmse(ub.v,b.v,b.mask),...
      'A_KF_prior_RMSE_V',rmse(ka.prior,a.v,val),'B_KF_prior_RMSE_V',rmse(kb.prior,b.v,b.mask)); %#ok<AGROW>
    if k==4
        % Preserve the observation mask in all exported traces.
        report.A_3RC=make_trace(a,ua,ka,pk,val);
        report.B_3RC=make_trace(b,ub,kb,pk,b.mask);
    end
end
rows=[rows{:}];
report.fixed=struct2table(rows);report.fits=fits;report.selected_order=best.order;
writetable(report.fixed,fullfile(outdir,'fixed_pole_metrics.csv'));
writetable(report.A_3RC,fullfile(outdir,'experiment_A_3RC_traces.csv'));
writetable(report.B_3RC,fullfile(outdir,'experiment_B_3RC_traces.csv'));
assert(max(abs([rows.B_open_loop_RMSE_V]-[29.82295 29.97812 29.97812 29.97812]))<5e-4,'B open-loop target mismatch');
assert(max(abs([rows.A_open_loop_RMSE_V]-[5.88307 5.90072 5.90072 5.90072]))<5e-4,'A open-loop target mismatch');
assert(max(abs([rows.A_KF_prior_RMSE_V]-[.1509 .2347 .2347 .2347]))<5e-4,'A KF target mismatch');
assert(max(abs([rows.B_KF_prior_RMSE_V]-[.1106 .1350 .1350 .1350]))<5e-4,'B KF target mismatch');
report.drift=Drift_Validation(fileA,fileB,fullfile(outdir,'drift'));
r=report.drift.orders;
% Replay the same frozen correction against each measured current.
ca=nonlinear_voltage_replay(a.i,a.dt,a.v(1),report.drift.parameters,report.drift.tau);
cb=nonlinear_voltage_replay(b.i,b.dt,b.v(1),report.drift.parameters,report.drift.tau);
assert(ca.valid && cb.valid,'Invalid corrected voltage trajectory.');
report.A_3RC.corrected_open_loop_V=ca.v;
report.B_3RC.corrected_open_loop_V=cb.v;
report.A_3RC.grid_power_W=a.grid;
report.B_3RC.grid_power_W=b.grid;
writetable(report.A_3RC,fullfile(outdir,'experiment_A_3RC_traces.csv'));
writetable(report.B_3RC,fullfile(outdir,'experiment_B_3RC_traces.csv'));
pa=rmse(persistence_prior(a.v,a.joint),a.v,val);
pb=rmse(persistence_prior(b.v,b.joint),b.v,b.mask);
report.comparison=report.fixed;
report.comparison.A_corrected_V=r.a_val_rmse;
report.comparison.B_corrected_V=r.b_rmse;
report.comparison.A_persistence_V=repmat(pa,4,1);
report.comparison.B_persistence_V=repmat(pb,4,1);
writetable(report.comparison,fullfile(outdir,'comparison.csv'));
f=figure('Color','w','Position',[100 100 1050 690]);tiledlayout(2,2,'TileSpacing','compact');
nexttile;bar([report.fixed.A_open_loop_RMSE_V r.a_val_rmse]);title('(a) Held-out A, open loop');label_panel(false);
nexttile;bar([report.fixed.B_open_loop_RMSE_V r.b_rmse]);title('(b) Independent B, open loop');label_panel(false);
nexttile;bar([report.fixed.A_KF_prior_RMSE_V;pa]);title('(c) Held-out A, one step');label_panel(true);
nexttile;bar([report.fixed.B_KF_prior_RMSE_V;pb]);title('(d) Independent B, one step');label_panel(true);
exportgraphics(f,fullfile(outdir,'paper_physical_RMSE.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(outdir,'paper_physical_RMSE.png'),'Resolution',300);
savefig(f,fullfile(outdir,'paper_physical_RMSE.fig'));
f=figure('Color','w','Position',[100 100 850 800]);tiledlayout(3,1,'TileSpacing','compact');
z=report.B_3RC;v=z.measured_voltage_V;v(~z.observed)=NaN;
nexttile;plot(z.time_s,z.reconstructed_current_A);ylabel('Current (A)');title('Independent B: reconstructed signed DC current');grid on
nexttile;plot(z.time_s,v,'k',z.time_s,z.open_loop_V,'--',z.time_s,z.corrected_open_loop_V,'-.',z.time_s,z.KF_prior_V,':','LineWidth',1.1);ylabel('Voltage (V)');legend('Measured','RLS open loop','Corrected','KF prior','Location','best');grid on
nexttile;plot(z.time_s,z.open_loop_SoE_pct,z.time_s,z.KF_SoE_pct);xlabel('Elapsed time (s)');ylabel('SoE (%)');legend('RLS estimate','KF estimate','Location','best');title('Model-dependent SoE estimates (not measured energy)');grid on
exportgraphics(f,fullfile(outdir,'paper_experiment_B_traces.pdf'),'ContentType','vector');
savefig(f,fullfile(outdir,'paper_experiment_B_traces.fig'));
save(fullfile(outdir,'paper_physical_results.mat'),'report');disp(report.fixed);
end
function e=rmse(p,v,m)
e=sqrt(mean((p(m)-v(m)).^2));
end
function t=make_trace(r,u,k,p,mask)
t=table(r.t,r.i,r.v,r.joint,mask,u.v,k.prior,k.posterior,u.soe_pct,k.soe,...
 state_of_energy(r.v+p(2)*r.i+sum(u.vp,2)),...
 'VariableNames',{'time_s','reconstructed_current_A','measured_voltage_V','observed','scored',...
 'open_loop_V','KF_prior_V','KF_posterior_V','open_loop_SoE_pct','KF_SoE_pct','voltage_derived_SoE_pct'});
end

function label_panel(prior)
ylabel('Voltage RMSE (V)');grid on
if prior
    xticks(1:5);xticklabels({'0-RC','1-RC','2-RC','3-RC','Last V'});
else
    xticks(1:4);xticklabels({'0-RC','1-RC','2-RC','3-RC'});legend('Fixed RLS','Corrected','Location','best');
end
end
