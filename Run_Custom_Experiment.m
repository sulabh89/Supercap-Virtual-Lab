function report=Run_Custom_Experiment(file,fraction,outdir)
% Fit fixed-pole RC models on a prefix and compare on a later suffix.
% CSV columns: time_s,current_A,voltage_V. Positive current is discharge.
% Example: r=Run_Custom_Experiment('data/custom_demo.csv',0.6);
% SPDX-License-Identifier: MIT
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'),fullfile(root,'src','matlab_helpers'));
if nargin==0
    [name,folder]=uigetfile('*.csv','Choose synchronized supercapacitor measurements');
    if isequal(name,0),report=[];return;end
    file=fullfile(folder,name);
end
if nargin<2,fraction=.6;end
if nargin<3,outdir=fullfile(root,'generated','custom');end
validateattributes(fraction,{'numeric'},{'scalar','finite','>',0,'<',1});
assert(isfile(file),'CSV file not found. Check the path and file name.');
t=readtable(file);names={'time_s','current_A','voltage_V'};
assert(all(ismember(names,t.Properties.VariableNames)),'Expected time_s,current_A,voltage_V.');
assert(~ismember('score_valid',t.Properties.VariableNames), ...
    'For the supplied laboratory files, run Run_Supercap_Lab to preserve observation masks.');
assert(all(varfun(@isnumeric,t(:,names),'OutputFormat','uniform')), ...
    'All three columns must be numeric. Use decimal points and remove unit labels from values.');
x=t{:,names};n=size(x,1);cut=floor(fraction*(n-1))+1;
assert(isnumeric(x)&&all(isfinite(x(:)))&&cut>=7&&cut<n,'Need finite data, 7 training samples and a test sample.');
dt=median(diff(x(:,1)));
assert(all(diff(x(:,1))>0)&&dt>0&&max(abs(diff(x(:,1))-dt))<=max(1e-10,dt*1e-6),'Provide a strictly increasing uniform time grid.');
i=x(:,2);v=x(:,3);k=(1:n)';train=k>1&k<=cut;test=k>cut;
assert(range_local(i(1:cut))>0,'Calibration current must vary.');
rec=struct('i',i,'v',v,'dt',dt,'mask',train);
[fits,best]=identify_RC_models_from_3RC_data(rec,[], 'bic',[17.6 .031 .0197 .000578 .905]);
traces=t(:,names);traces.test=test;traces.persistence_V=[v(1);v(1:end-1)];
score=@(z)sqrt(mean((z(test)-v(test)).^2));
data=zeros(4,7);
for j=1:4
    p=fits(j).p;u=ground_truth_3RC_voltage(i,dt,p,v(1),'terminal');
    q=choose_diffusion(i(1:cut),v(1:cut),dt,p);
    h=kalman_filter_RC(i,v,dt,p,k>1,q,1,1,5);
    traces.(sprintf('open_%dRC_V',j-1))=u.v;
    traces.(sprintf('prior_%dRC_V',j-1))=h.prior;
    traces.(sprintf('open_%dRC_SoE_pct',j-1))=u.soe_pct;
    traces.(sprintf('KF_%dRC_SoE_pct',j-1))=h.soe;
    data(j,:)=[j-1 fits(j).bic fits(j).active_bounds q score(u.v) score(h.prior) score(traces.persistence_V)];
end
metrics=array2table(data,'VariableNames',{'order','training_BIC','bound_active','q','open_RMSE_V','KF_RMSE_V','persistence_RMSE_V'});
report=struct('metrics',metrics,'traces',traces,'fits',{fits},'training_BIC_order',best.order);
if ~isfolder(outdir),mkdir(outdir);end
writetable(metrics,fullfile(outdir,'metrics.csv'));writetable(traces,fullfile(outdir,'traces.csv'));
save(fullfile(outdir,'fit.mat'),'report');
disp(metrics);
fprintf('Training BIC selected %d-RC. Test scores use %d samples.\n',best.order,sum(test));
fprintf('Results written to %s\n',outdir);
plot_custom(traces,best.order,outdir);
end
function q=choose_diffusion(i,v,dt,p)
mask=(1:numel(v))'>1;best=Inf;q=0;
for s=[0 1e-4 1e-3 .01 .1 1 10 100]
    h=kalman_filter_RC(i,v,dt,p,mask,s,1,1,5);
    e=mean((h.prior(mask)-v(mask)).^2);
    if e<best,best=e;q=s;end
end
end
function y=range_local(x)
y=max(x)-min(x);
end
