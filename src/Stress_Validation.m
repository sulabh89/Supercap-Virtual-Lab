function results=Stress_Validation(csvFile,outdir)
% Reproducible stress tests for the same fixed-pole RLS simulator.
% Seven synthetic conditions; repeated-prefix and preprocessing sensitivity
% on ONE authorized measured-current record (optional).
% SPDX-License-Identifier: MIT
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src','matlab_helpers'));
if nargin<1,csvFile='';end
if nargin<2||isempty(outdir),outdir=fullfile(root,'generated');end
if ~exist(outdir,'dir'),mkdir(outdir);end
p=[17.6 .031 .0197 (.0197*.141) .905 (.905*266.6) 5.78e-4 (5.78e-4*99996)];
[tau,ix]=sort(p(4:2:end));R=p(3:2:end);prior=[p(1:2) R(ix)];
d=[20 2 4 2 12 10 20 10 25 40 30 40 70 100 100 300 100 650 300];
P=1000*[0 20 0 -20 0 10 0 -10 0 6 0 -6 0 2 -2 0 1.5 0 -.5];
fd=[.020 .020 .015 .020 .025 .040 .020 .030 .050];fP=1000*[0 12 0 -12 0 18 0 -18 0];
es=readmatrix(fullfile(root,'data','synthetic_noise_slow.csv'));ef=readmatrix(fullfile(root,'data','synthetic_noise_fast.csv'));
v=p;v(1)=1.2*p(1);v(2)=.8*p(2);v(3:2:end)=p(3:2:end).*[1.2 .8 1.2];
names=["Matched clean","0.1 V noise","0.5 V noise","C/R variation","Pole mismatch","Combined stress","Slow-only fit"];
plant={p p p v p v p};dictionary={tau tau tau tau tau.*[.8 1.2 .8] tau.*[.8 1.2 .8] tau};noise=[0 .1 .5 0 0 .1 0];rows=cell(1,0);
for j=1:numel(names)
    a=make_record(plant{j},d,P,.2,false,noise(j),es);
    b=make_record(plant{j},fd,fP,.0005,false,noise(j),ef);
    c=make_record(plant{j},d,P,.2,true,noise(j),es);
    f=make_record(plant{j},fd,fP,.0005,true,noise(j),ef);
    tr=[a b];if j==7,fitdata=a;else,fitdata=tr;end
    [fits,best]=identify_RC_models_from_3RC_data(fitdata,dictionary{j},'bic',[20 .05 .05 .05 .05]);
    for k=1:4
        u=ground_truth_3RC_voltage(c.i,c.dt,fits(k).p,c.v(1),'terminal');
        z=ground_truth_3RC_voltage(f.i,f.dt,fits(k).p,f.v(1),'terminal');
        sc=sqrt(mean((u.v(c.mask)-c.clean(c.mask)).^2));fc=sqrt(mean((z.v(f.mask)-f.clean(f.mask)).^2));
        so=sqrt(mean((u.v(c.mask)-c.v(c.mask)).^2));fo=sqrt(mean((z.v(f.mask)-f.v(f.mask)).^2));
        rows{end+1}=struct('scenario',names(j),'order',k-1,'training_rmse',fits(k).rmse,'selected_order',best.order,...
            'slow_clean_rmse',sc,'fast_clean_rmse',fc,'balanced_clean_rmse',sqrt((sc^2+fc^2)/2),...
            'slow_observed_rmse',so,'fast_observed_rmse',fo,'balanced_observed_rmse',sqrt((so^2+fo^2)/2),...
            'slow_soe_rmse_pp',sqrt(mean((u.soe_pct-state_of_energy(c.vc)).^2)),...
            'slow_energy_rmse_Wh',sqrt(mean((u.energy_wh-c.energy).^2)),'active_bounds',fits(k).active_bounds,...
            'saturated_train_samples',a.saturated+b.saturated,'saturated_test_samples',c.saturated+f.saturated); %#ok<AGROW>
    end
end
results.synthetic=struct2table([rows{:}]);writetable(results.synthetic,fullfile(outdir,'synthetic_stress_metrics.csv'));
% Noisy synthetic identifiability diagnostic, with a known clean initial sample.
a=make_record(p,d,P,.2,false,0,es);b=make_record(p,fd,fP,.0005,false,0,ef);
a.v=a.v+[0;es(2:end)];b.v=b.v+[0;ef(2:end)];
[fit,~]=identify_RC_models_from_3RC_data([a b],tau,'bic',[20 .05 .05 .05 .05]);
results.uncertainty=parameter_uncertainty([a b],fit(4),tau,[1/20 .05 .05 .05 .05],'Synthetic 0.1 V noise');
if strlength(string(csvFile))>0
    q=read_supercap_experiment(csvFile,.2);rrows=cell(1,0);
    for frac=[.4 .5 .6 .7 .8]
        [fits,best,cal,val,cut]=fit_prefix(q,frac,tau,prior);
        for k=1:5
            [pk,name]=choose(fits,k,p);m=score_model(q,pk,val);
            rrows{end+1}=struct('fraction',frac,'split_s',q.t(cut),'model',name,'n',m.n,'rmse',m.rmse,'mae',m.mae,'bias',m.bias,'selected_order',best.order); %#ok<AGROW>
        end
        if frac==.6,fit60=fits;cal60=cal;val60=val;end
    end
    results.prefix=struct2table([rrows{:}]);writetable(results.prefix,fullfile(outdir,'experimental_prefix_validation.csv'));
    prows=cell(1,0);
    for dt=[.1 .2 .5]
        s=read_supercap_experiment(csvFile,dt);
        modes="direction flag";if dt==.2,modes=["direction flag","reference sign sensitivity"];end
        for mode=modes
            z=s;if mode~="direction flag",nonzero=s.cmd~=0;z.i(nonzero)=s.ref_signed(nonzero);end
            [fits,best,~,val]=fit_prefix(z,.6,tau,prior);
            for k=1:5
                [pk,name]=choose(fits,k,p);m=score_model(z,pk,val);
                prows{end+1}=struct('dt_s',dt,'current_mode',mode,'model',name,'n',m.n,'rmse',m.rmse,'mae',m.mae,'bias',m.bias,'selected_order',best.order); %#ok<AGROW>
            end
        end
    end
    results.preprocessing=struct2table([prows{:}]);writetable(results.preprocessing,fullfile(outdir,'experimental_preprocessing_sensitivity.csv'));
    groups=["charge","discharge","Vt < 100 V","Vt >= 100 V"];masks={q.i<0,q.i>=0,q.v<100,q.v>=100};grows=cell(1,0);
    for j=1:4
        for k=1:5
            [pk,name]=choose(fit60,k,p);m=score_model(q,pk,val60&masks{j});
            grows{end+1}=struct('group',groups(j),'model',name,'n',m.n,'rmse',m.rmse,'mae',m.mae,'bias',m.bias,'max_error',m.max_error); %#ok<AGROW>
        end
    end
    results.conditions=struct2table([grows{:}]);writetable(results.conditions,fullfile(outdir,'experimental_condition_metrics.csv'));
    q.mask=cal60;results.uncertainty=[results.uncertainty;parameter_uncertainty(q,fit60(4),tau,[1/prior(1) prior(2:end)],'Physical 60% calibration')];
    results.timing=q.channel_timing;writetable(results.timing,fullfile(outdir,'experimental_sampling_audit.csv'));
end
writetable(results.uncertainty,fullfile(outdir,'parameter_uncertainty.csv'));
save(fullfile(outdir,'stress_results.mat'),'results');
plot_stress(results,outdir);
end
function r=make_record(p,d,P,dt,variant,noise,fixture)
if variant,old=P;P=.82*P;sel=mod(0:numel(P)-1,3)==0;P(sel)=-.74*old(sel);end
n=round(sum(d)/dt);t=(0:n)';ends=round(cumsum(d)/dt);cmd=zeros(n+1,1);
for k=1:numel(t),j=find(t(k)<ends,1);if isempty(j),j=numel(P);end;cmd(k)=P(j);end
s=power_to_current_profile_3RC(cmd,dt,p,320);e=fixture(:)*noise/.1;if ~variant,e=flipud(e);end;e(1)=0;
assert(numel(e)==numel(s.v));r=struct('i',s.i,'v',s.v+e,'clean',s.v,'vc',s.vc,'energy',s.energy_wh,...
    'dt',dt,'mask',[false;true(numel(s.v)-1,1)],'saturated',sum(s.saturated));
end
function [fits,best,ca,va,cut]=fit_prefix(q,frac,tau,prior)
n=numel(q.t);cut=floor(frac*(n-1))+1;ca=q.mask&((1:n)'<=cut);va=q.mask&((1:n)'>cut);
train=q;train.mask=ca;[fits,best]=identify_RC_models_from_3RC_data(train,tau,'bic',prior);
end
function [p,name]=choose(fits,k,nominal)
if k==5,p=nominal;name="Nominal 3-RC";else,p=fits(k).p;name=string(k-1)+"-RC RLS";end
end
function m=score_model(q,p,mask)
z=ground_truth_3RC_voltage(q.i,q.dt,p,q.v(1),'terminal');m=voltage_metrics(q.v,z.v,mask);
end
function plot_stress(r,outdir)
fig=figure('Color','w','Name','Sensitivity and robust validation');tiledlayout(2,1);
a=nexttile;hold(a,'on');for k=0:3,z=r.synthetic(r.synthetic.order==k,:);plot(a,1:height(z),max(z.balanced_clean_rmse,1e-8),'-o','DisplayName',sprintf('%d-RC',k));end
set(a,'YScale','log','XTick',1:7,'XTickLabel',r.synthetic.scenario(r.synthetic.order==0));xtickangle(a,25);ylabel(a,'Balanced clean RMSE (V)');title(a,'Independent synthetic stress tests');legend(a,'Location','best');grid(a,'on');
a=nexttile;if isfield(r,'prefix'),hold(a,'on');for k=0:4,if k==4,name="Nominal 3-RC";else,name=string(k)+"-RC RLS";end;z=r.prefix(r.prefix.model==name,:);plot(a,z.fraction*100,z.rmse,'-o','DisplayName',name);end;legend(a,'Location','best');xlabel(a,'Calibration fraction (%)');ylabel(a,'Held-out RMSE (V)');title(a,'Chronological prefix sensitivity');grid(a,'on');else,axis(a,'off');text(a,.5,.5,'Provide authorized experimental CSV for physical sensitivity','HorizontalAlignment','center');end
savefig(fig,fullfile(outdir,'stress_validation.fig'));exportgraphics(fig,fullfile(outdir,'stress_validation.pdf'),'ContentType','vector');exportgraphics(fig,fullfile(outdir,'stress_validation.png'),'Resolution',600);
end
