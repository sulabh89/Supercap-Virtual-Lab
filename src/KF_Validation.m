function out=KF_Validation(s,fs,test,ftest,fits,experiment,outdir)
% Calibration-only tuning, 12 independent synthetic noise trials,
% physical held-out estimation and chronological prefix sensitivity.
% SPDX-License-Identifier: MIT
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src','matlab_helpers'));
diffusionGrid=[0 1e-4 1e-3 .01 .1 1 10 100];
C={s,fs};T={test,ftest};dt=[.2 .0005];labels=["Slow","Fast"];names=["slow","fast"];
rows=cell(1,0);trials=cell(1,0);tuning=cell(1,0);physical=cell(1,0);prefix=cell(1,0);
for j=1:2
    calNoise=readmatrix(fullfile(root,'data',"kf_calibration_noise_"+names(j)+".csv"));
    testNoise=readmatrix(fullfile(root,'data',"kf_test_noise_"+names(j)+".csv"));
    tr=C{j};te=T{j};mask=[false;true(numel(te.v)-1,1)];ca=[false;true(numel(tr.v)-1,1)];
    L=size(testNoise,2);assert(numel(calNoise)==numel(tr.v)&&size(testNoise,1)==numel(te.v)&&L==12);
    si=.05;s0=.1;
    for sigma=[.1 .5]
        cv=tr.v+calNoise(:)*sigma/.1;tv=te.v+testNoise*sigma/.1;
        for k=1:numel(fits)
            p=fits(k).p;
            [q,tune]=select(tr.i,cv,dt(j),p,ca,sigma,si,s0,diffusionGrid,labels(j),k-1,1);
            tuning{end+1}=tune; %#ok<AGROW>
            u=ground_truth_3RC_voltage(te.i,dt(j),p,te.v(1),'terminal');
            shift=tv(1,:)-te.v(1);uv=u.v+shift;ue=state_of_energy(u.vc+shift);
            z=kalman_filter_RC(te.i,tv,dt(j),p,mask,q,sigma^2,si,s0);
            better=0;
            for l=1:L
                a=err(ue(:,l),te.soe_pct,mask);b=err(z.soe(:,l),te.soe_pct,mask);better=better+(b<a);
                trials{end+1}=struct('dataset',labels(j),'order',k-1,'sigma_v',sigma,'trial',l,'q_v2_per_s',q,...
                    'openloop_v_rmse',err(uv(:,l),te.v,mask),'kf_prior_v_rmse',err(z.prior(:,l),te.v,mask),...
                    'kf_posterior_v_rmse',err(z.posterior(:,l),te.v,mask),'openloop_soe_rmse_pp',a,'kf_soe_rmse_pp',b); %#ok<AGROW>
            end
            rows{end+1}=struct('dataset',labels(j),'order',k-1,'sigma_v',sigma,'trial_count',L,'q_v2_per_s',q,'n_per_trial',sum(mask),...
                'openloop_clean_rmse',err(uv,te.v,mask),'kf_prior_clean_rmse',err(z.prior,te.v,mask),...
                'kf_posterior_clean_rmse',err(z.posterior,te.v,mask),'kf_prior_observed_rmse',err(z.prior,tv,mask),...
                'openloop_soe_rmse_pp',err(ue,te.soe_pct,mask),'kf_soe_rmse_pp',err(z.soe,te.soe_pct,mask),'kf_trials_improve_soe',better); %#ok<AGROW>
            if j==1&&sigma==.5&&k==4
                synplot=struct('t',(0:numel(te.v)-1)'*dt(j),'truth',te,'open_soe',ue,'filter',z);
            end
        end
    end
end
out.synthetic=struct2table([rows{:}]);out.trials=struct2table([trials{:}]);
writetable(out.synthetic,fullfile(outdir,'kf_synthetic_metrics.csv'));writetable(out.trials,fullfile(outdir,'kf_synthetic_trials.csv'));
if ~isempty(experiment)
    r=experiment.record;cal=experiment.calibration_mask;val=experiment.validation_mask;
    groups=["All","Charge","Nonnegative current","Vt < 100 V","Vt >= 100 V"];
    masks={val,val&(r.i<0),val&(r.i>=0),val&(r.v<100),val&(r.v>=100)};
    persist=zeros(size(r.v));last=r.v(1);
    for j=1:numel(r.v),persist(j)=last;if r.mask(j),last=r.v(j);end,end
    for k=1:numel(experiment.fits)
        p=experiment.fits(k).p;
        [q,tune]=select(r.i,r.v,r.dt,p,cal,1,1,5,diffusionGrid,"Physical",k-1,.6);
        tuning{end+1}=tune; %#ok<AGROW>
        u=ground_truth_3RC_voltage(r.i,r.dt,p,r.v(1),'terminal');
        z=kalman_filter_RC(r.i,r.v,r.dt,p,r.mask,q,1,1,5);
        for j=1:numel(groups)
            physical{end+1}=score_real(r,u,z,persist,masks{j},k-1,groups(j),.6,q); %#ok<AGROW>
        end
        if k==4
            row60=physical{end-4};
            out.physical3=struct('record',r,'open',u,'filter',z,'cut_s',experiment.domain.split_time_s,'parameters',p);
        end
    end
    out.physical=struct2table([physical{:}]);writetable(out.physical,fullfile(outdir,'kf_experimental_metrics.csv'));
    % Use the same nominal dictionary and prior as Experiment_Main.
    nominal=[17.6 .031 .0197 (.0197*.141) .905 (.905*266.6) 5.78e-4 (5.78e-4*99996)];
    [tau,ix]=sort(nominal(4:2:end));rp=nominal(3:2:end);prior=[nominal(1:2) rp(ix)];
    index=(1:numel(r.t))';
    for frac=[.4 .5 .6 .7 .8]
        if frac==.6,prefix{end+1}=row60;continue,end %#ok<AGROW>
        cut=floor(frac*(numel(r.t)-1))+1;ca=r.mask&(index<=cut);va=r.mask&(index>cut);
        tr=r;tr.mask=ca;f=identify_RC_models_from_3RC_data(tr,tau,'bic',prior);p=f(4).p;
        [q,tune]=select(r.i,r.v,r.dt,p,ca,1,1,5,diffusionGrid,"Physical prefix",3,frac);
        tuning{end+1}=tune; %#ok<AGROW>
        u=ground_truth_3RC_voltage(r.i,r.dt,p,r.v(1),'terminal');z=kalman_filter_RC(r.i,r.v,r.dt,p,r.mask,q,1,1,5);
        prefix{end+1}=score_real(r,u,z,persist,va,3,"All",frac,q); %#ok<AGROW>
    end
    out.prefix=struct2table([prefix{:}]);writetable(out.prefix,fullfile(outdir,'kf_prefix_metrics.csv'));
end
out.tuning=struct2table([tuning{:}]);writetable(out.tuning,fullfile(outdir,'kf_tuning.csv'));
out.synthetic3=synplot;
fig=figure('Name','RLS and multistate KF','Color','w','Position',[100 100 850 900]);
np=1+3*isfield(out,'physical3');tiledlayout(np,1,'TileSpacing','compact','Padding','compact');
nexttile;plot(synplot.t,sqrt(mean((synplot.open_soe-synplot.truth.soe_pct).^2,2)),'Color',[.8 .35 .08]);hold on
plot(synplot.t,sqrt(mean((synplot.filter.soe-synplot.truth.soe_pct).^2,2)),'Color',[0 .45 .70]);grid on
legend('RLS open loop','RLS + KF','Location','best');xlabel('Time (s)');ylabel('RMSE (pp)');title('(a) Synthetic 3-RC SoE RMSE over 12 trials (0.5 V noise)');
if isfield(out,'physical3')
    r=out.physical3.record;u=out.physical3.open;z=out.physical3.filter;v=r.v;v(~r.mask)=NaN;
    nexttile;plot(r.t,v,'k',r.t,u.v,'--','LineWidth',1.1);hold on;plot(r.t,z.prior,'Color',[0 .45 .70]);
    xline(out.physical3.cut_s,':','Validation','HandleVisibility','off');grid on;ylabel('Voltage (V)');xlabel('Time (s)');title('(b) Physical 3-RC voltage prediction');
    legend('Measured','RLS open loop','KF one-step prediction','Location','best');
    nexttile;plot(r.t,u.v-v,'Color',[.8 .35 .08]);hold on;plot(r.t,z.prior-v,'Color',[0 .45 .70]);yline(0,':');
    xline(out.physical3.cut_s,':','Validation','HandleVisibility','off');grid on;ylabel('Error (V)');xlabel('Time (s)');title('(c) Physical prediction residuals');
    legend('RLS open loop','KF one-step prediction','Location','best');
    p=out.physical3.parameters;derived=state_of_energy(v+p(2)*r.i+sum(u.vp,2));
    nexttile;plot(r.t,derived,'k',r.t,u.soe_pct,'--');hold on;plot(r.t,z.soe,'Color',[0 .45 .70]);
    xline(out.physical3.cut_s,':','Validation','HandleVisibility','off');grid on;ylabel('SoE (%)');xlabel('Time (s)');title('(d) Physical model-dependent SoE estimates');
    legend('Voltage-derived diagnostic','RLS open loop','KF posterior','Location','best');
end
savefig(fig,fullfile(outdir,'kf_validation.fig'));exportgraphics(fig,fullfile(outdir,'kf_validation.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(outdir,'kf_validation.png'),'Resolution',600);
end
function [q,rows]=select(i,v,dt,p,mask,sigma,si,s0,diffusionGrid,label,order,frac)
n=find(mask,1,'last');i=i(1:n);v=v(1:n);mask=mask(1:n);e=zeros(size(diffusionGrid));rows=cell(1,0);
for j=1:numel(diffusionGrid)
    z=kalman_filter_RC(i,v,dt,p,mask,diffusionGrid(j),sigma^2,si,s0);e(j)=err(z.prior,v,mask);
    rows{j}=struct('dataset',label,'order',order,'sigma_v',sigma,'calibration_fraction',frac,'sigma_i_a',si,'sigma_pol_a',s0,'q_v2_per_s',diffusionGrid(j),...
        'calibration_prior_rmse',e(j),'selected',false); %#ok<AGROW>
end
rows=[rows{:}];
[~,j]=min(e);rows(j).selected=true;q=diffusionGrid(j);
end
function m=score_real(r,u,z,persist,mask,order,group,frac,q)
e=r.v-z.prior;pair=mask(2:end)&mask(1:end-1);next=e(2:end);prev=e(1:end-1);
lag=NaN;if sum(pair)>2,c=corrcoef(next(pair),prev(pair));lag=c(1,2);end
m=struct('order',order,'group',group,'calibration_fraction',frac,'n',sum(mask),'sigma_v',1,'q_v2_per_s',q,...
    'persistence_rmse',err(persist,r.v,mask),'openloop_rmse',err(u.v,r.v,mask),...
    'kf_prior_rmse',err(z.prior,r.v,mask),'kf_posterior_rmse',err(z.posterior,r.v,mask),...
    'kf_prior_mae',mean(abs(e(mask))),'mean_nis',mean(e(mask).^2./z.innovation_variance(mask)),'innovation_lag1',lag);
end
function e=err(a,b,mask)
d=a(mask,:)-b(mask,:);e=sqrt(mean(d(:).^2));
end
