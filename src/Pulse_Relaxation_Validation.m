function report=Pulse_Relaxation_Validation(outdir)
% Synthetic known-truth test, not hardware data. Free time constants within
% separated nominal-scale intervals; fast pulses + long relaxation.
% SPDX-License-Identifier: MIT
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src','matlab_helpers'));
if nargin<1,outdir='generated_pulse';end
if ~isfolder(outdir),mkdir(outdir);end
tau=[.0197*.141 .000578*99996 .905*266.6];rp=[.0197 .000578 .905];truth=[17.6 .031 rp tau.*[1.13 .87 1.18]];
train={record(1,0,truth),record(2,0,truth)};test={record(1,1,truth),record(2,1,truth)};
noise={readmatrix(fullfile(root,'data','pulse_noise_fast.csv')),readmatrix(fullfile(root,'data','pulse_noise_slow.csv'))};
lo=[10 1e-5 1e-6 1e-6 1e-6 .5*tau];hi=[30 .2 1 1 1 2*tau];
starts=[20 .05 .05 .005 .7 tau;17.6 .031 rp tau;20 .05 .025 .002 .65 tau.*[.7 1.3 .8]];
rows=cell(1,0);parameters=cell(6,1);c=0;
for sigma=[0 .002 .02]
    for kind=1:2
        if kind==1,which=[1 2];name="Fast + slow";else,which=2;name="Slow only";end
        obj=Inf;p=truth;
        for j=1:size(starts,1)
            [o,z]=bounded_lm(@(x)residual(x,train,noise,sigma,which),starts(j,:),lo,hi,260);
            if o<obj,obj=o;p=z(:).';end
        end
        c=c+1;parameters{c}=p;
        f=simulate(test{1},p);s=simulate(test{2},p);df=f.v(2:end)-test{1}.v(2:end);ds=s.v(2:end)-test{2}.v(2:end);
        ew=.5*(p(1)*s.vc.^2-truth(1)*test{2}.vc.^2)/3600;
        rows{c}=struct('sigma_v',sigma,'training',name,'parameters',strjoin(string(p),';'),'train_rmse',sqrt(obj),...
         'test_fast_rmse',sqrt(mean(df.^2)),'test_slow_rmse',sqrt(mean(ds.^2)),...
         'max_tau_error_pct',max(abs(100*(p(6:8)./truth(6:8)-1))),...
         'max_r_error_pct',max(abs(100*(p(3:5)./truth(3:5)-1))),...
         'energy_rmse_wh',sqrt(mean(ew(2:end).^2)));
    end
end
rows=[rows{:}];
report.metrics=struct2table(rows);report.truth=truth;report.parameters=parameters;
writetable(report.metrics,fullfile(outdir,'pulse_relaxation_metrics.csv'));
assert(rows(3).test_fast_rmse<.0002&&rows(3).max_tau_error_pct<5);
assert(rows(4).test_fast_rmse>.01&&rows(4).test_fast_rmse/rows(3).test_fast_rmse>100);
assert(rows(5).test_slow_rmse<.002,'Noisy pulse benchmark outside expected range');
f=figure('Color','w','Position',[100 100 850 850]);tiledlayout(4,1,'TileSpacing','compact','Padding','compact');
for i=1:2
    r=test{i};if i==1,t=r.t*1000;label='Time (ms)';else,t=r.t;label='Time (s)';end
    nexttile;plot(t,r.i,'Color',[0 .45 .7]);ylabel('Current (A)');xlabel(label);grid on
    a=simulate(r,parameters{3});b=simulate(r,parameters{4});
    nexttile;plot(t,b.v-r.v,'--',t,a.v-r.v,'LineWidth',1.1);ylabel('Error (V)');xlabel(label);
    legend('Slow only','Fast + slow','Location','best');grid on
end
exportgraphics(f,fullfile(outdir,'Figure_8.pdf'),'ContentType','vector');exportgraphics(f,fullfile(outdir,'Figure_8.png'),'Resolution',600);
disp(report.metrics);save(fullfile(outdir,'pulse_report.mat'),'report');
end
function r=record(rate,variant,p)
if rate==1
 dt=.0005;last=.6;
 if variant==0,blocks=[.015 .023 80;.055 .072 -75;.12 .146 60;.205 .211 -95;.28 .31 90;.42 .44 -85];else,blocks=[.02 .032 -65;.07 .075 105;.115 .138 -90;.21 .24 80;.33 .339 -70;.46 .489 55];end
else
 dt=.2;if variant==0,last=1940;blocks=[20 120 20;450 550 -20;850 930 25;1230 1310 -25;1590 1640 25];else,last=1840;blocks=[30 105 25;430 505 -25;785 885 18;1190 1290 -18;1550 1590 20];end
end
t=(0:round(last/dt))'*dt;i=zeros(size(t));
for j=1:size(blocks,1),i(t>=blocks(j,1)-1e-10 & t<blocks(j,2)-1e-10)=blocks(j,3);end
r=struct('t',t,'i',i,'dt',dt);s=simulate(r,p);r.v=s.v;r.vc=s.vc;
end
function z=simulate(r,p)
p=p(:).';v=[p(1:2) reshape([p(3:5);p(6:8)],1,[])];
z=ground_truth_3RC_voltage(r.i,r.dt,v,320,'capacitor');
end
function e=residual(p,train,noise,sigma,which)
e=[];
for j=which
    s=simulate(train{j},p);v=train{j}.v+sigma*noise{j}(:);
    e=[e;s.v(2:end)-v(2:end)]; %#ok<AGROW>
end
end
