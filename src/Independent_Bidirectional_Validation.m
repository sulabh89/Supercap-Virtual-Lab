function report = Independent_Bidirectional_Validation(fileA,fileB,outdir)
% Independent-record replay and nested pole/covariance selection.
% Copy this file to src/ of the multistate RLS-KF simulator.
% SPDX-License-Identifier: MIT
% Only the first 60% of record A is used to select or estimate transferred models.
% Record B is scored once with frozen parameters; local B fitting is a separate diagnostic.
% The first valid terminal voltage initializes each replay; all pre-update KF
% predictions use only previous observed voltages. Base MATLAB; no toolbox.
if nargin<3,outdir='independent_validation';end
if ~isfolder(outdir),mkdir(outdir);end
here=fileparts(mfilename('fullpath'));addpath(here,fullfile(here,'matlab_helpers'));
a=read_supercap_experiment(fileA,.2);b=read_supercap_experiment(fileB,.2);
assert(a.raw_rows==638525 && b.raw_rows==1411244,'Use the two specified records in A/B order');
n=numel(a.t);idx=(1:n)';c40=floor(.4*(n-1))+1;c60=floor(.6*(n-1))+1;
fit=a.mask&idx<=c40; tune=a.mask&idx>c40&idx<=c60;
cal=a.mask&idx<=c60; hold=a.mask&idx>c60;
nom=[17.6 .031 .0197 .0197*.141 .905 .905*266.6 .000578 .000578*99996];
[t0,ix]=sort(nom(4:2:end));r0=nom(3:2:end);r0=r0(ix);
td=unique([t0 .2 .6 2 6 20 60 200]);X=rls_regressors(a.i,a.dt,td);y=a.v(1)-a.v;
ra=a;ra.mask=cal;fixed=identify_RC_models_from_3RC_data(ra,t0,'bic',[nom(1:2),r0]);
pa=persistence(a);pb=persistence(b);qgrid=[0 1e-4 1e-3 .01 .1 1 10 100];
siggrid=[.05 .1 .25 .5 1];igrid=[.05 .25 1 2];search=cell(1,0);rows=cell(1,0);
for m=0:3
    if m==0,sets=zeros(1,0);else,sets=nchoosek(1:numel(td),m);end
    best=Inf;bestj=1;
    for j=1:size(sets,1)
        ix=sets(j,:);tau=td(ix);col=[1 2 ix+2];D=X(:,col);
        theta0=theta_prior(tau,t0,r0);
        th=conditional_fit(D(fit,:),y(fit),theta0,false);
        err=sqrt(mean((D(tune,:)*th-y(tune)).^2));
        search{end+1}=struct('order',m,'poles_s',string(mat2str(tau,12)),'tune_rmse',err); %#ok<AGROW>
        if err<best-1e-9,best=err;bestj=j;end
    end
    ix=sets(bestj,:);tau=td(ix);D=X(:,[1 2 ix+2]);theta0=theta_prior(tau,t0,r0);
    inner=conditional_fit(D(fit,:),y(fit),theta0,false);pin=pack(inner,tau);
    final=conditional_fit(D(cal,:),y(cal),theta0,true);p=pack(final,tau);
    [q,sv,si,nll,nins]=choose_covariance(a,pin,tune,c60,qgrid,siggrid,igrid);
    p_fixed=fixed(m+1).p;
    qfixed=choose_q(a,p_fixed,cal,qgrid);
    [row1,za,zb,ua,ub]=row_metrics(a,b,p_fixed,hold,pa,pb,qfixed,1,1,"Fixed nominal poles",m,NaN,NaN,NaN);
    [row2,za2,zb2,ua2,ub2]=row_metrics(a,b,p,hold,pa,pb,q,sv,si,"Selected poles",m,best,nll,nins);
    rows(end+1:end+2)={row1,row2}; %#ok<AGROW>
    if m==3,plots=struct('p',p,'u',ub2,'z',zb2,'u0',ub,'z0',zb);end
end
report.transfer=struct2table([rows{:}]);report.poles=struct2table([search{:}]);
writetable(report.transfer,fullfile(outdir,'cross_record_metrics.csv'));
writetable(report.poles,fullfile(outdir,'pole_candidates.csv'));
% Secondary, separate local B calibration and suffix validation (not independent transfer).
c=floor(.6*(numel(b.t)-1))+1;idx=(1:numel(b.t))';bc=b.mask&idx<=c;bv=b.mask&idx>c;
rb=b;rb.mask=bc;[bf,best]=identify_RC_models_from_3RC_data(rb,t0,'bic',[nom(1:2),r0]);local=cell(1,0);
for m=0:3
    p=bf(m+1).p;q=choose_q(b,p,bc,qgrid);u=ground_truth_3RC_voltage(b.i,b.dt,p,b.v(1),'terminal');
    z=kalman_filter_RC(b.i,b.v,b.dt,p,b.mask,q,1,1,5);
    local{end+1}=struct('order',m,'parameters',strjoin(string(p),';'),'bic',bf(m+1).bic,'q',q,'cal_rmse',rmse(u.v,b.v,bc),'val_rmse',rmse(u.v,b.v,bv),'kf_prior_rmse',rmse(z.prior,b.v,bv),'kf_post_rmse',rmse(z.posterior,b.v,bv)); %#ok<AGROW>
end
report.local=struct2table([local{:}]);report.local_selected=best.order;
writetable(report.local,fullfile(outdir,'local_B_metrics.csv'));
report.counts=[sum(fit),sum(tune),sum(cal),sum(hold),sum(b.mask),sum(bc),sum(bv)];
nomA=ground_truth_3RC_voltage(a.i,a.dt,nom,a.v(1),'terminal');
nomB=ground_truth_3RC_voltage(b.i,b.dt,nom,b.v(1),'terminal');
report.nominal=[rmse(nomA.v,a.v,hold),rmse(nomB.v,b.v,b.mask),rmse(nomB.v,b.v,bv)];
report.persistence=[rmse(pa,a.v,hold),rmse(pb,b.v,b.mask),rmse(pb,b.v,bv)];
% Numerical cross-check targets; run after extracting the prior MATLAB package.
r=report.transfer(report.transfer.family=="Selected poles"&report.transfer.order==3,:);
assert(max(abs([r.a_openloop r.a_prior r.b_openloop r.b_prior r.b_nis]-[5.88306992 .17616368 29.82295088 .11476655 .79005315]))<5e-4,'Cross-record targets disagree');
assert(all(report.counts==[1081 543 1624 1077 6071 3642 2429]));
assert(abs(report.local.val_rmse(4)-22.16043133)<1e-4);
disp(report.transfer);disp(report.local);
% Rebuild the external record figure with MATLAB.
v=b.v;v(~b.mask)=NaN;f=figure('Color','w','Position',[100 100 850 950]);
tiledlayout(5,1,'TileSpacing','compact','Padding','compact');
nexttile;plot(b.t,b.grid/1000,'k');ylabel('Power (kW)');title('(a) Measured grid power');grid on
nexttile;plot(b.t,b.i,'Color',[0 .45 .70]);ylabel('Current (A)');title('(b) Reconstructed signed DC current');grid on
nexttile;plot(b.t,v,'k',b.t,nomB.v,':',b.t,plots.u0.v,'--',b.t,plots.u.v,'-.',b.t,plots.z.prior,'LineWidth',1);ylabel('Voltage (V)');title('(c) Independent terminal-voltage replay');legend('Measured','Nominal 3-RC','Fixed-pole RLS','Selected-pole RLS','Selected-pole KF prior','Location','best');grid on
nexttile;plot(b.t,plots.z0.prior-v,'--',b.t,plots.z.prior-v);ylabel('Error (V)');title('(d) One-step voltage prediction residuals');legend('Fixed-pole KF','Selected-pole KF');grid on
nexttile;dv=v+plots.p(2)*b.i+sum(plots.u.vp,2);plot(b.t,state_of_energy(dv),'k',b.t,plots.u.soe_pct,'-.',b.t,plots.z.soe);ylabel('SoE (%)');xlabel('Elapsed time (s)');title('(e) Model-dependent SoE diagnostic');legend('Voltage-derived estimate','Selected-pole RLS','KF posterior','Location','best');grid on
exportgraphics(f,fullfile(outdir,'Figure_7.pdf'),'ContentType','vector');exportgraphics(f,fullfile(outdir,'Figure_7.png'),'Resolution',600);
save(fullfile(outdir,'validation_report.mat'),'report');
end
function theta=theta_prior(tau,t0,r0)
if isempty(tau),rs=[];else,rs=exp(interp1(log(t0),log(r0),log(tau),'linear'));end
theta=[1/17.6;.031;rs(:)];
end
function th=conditional_fit(X,y,theta0,recur)
s=.05;P0=1e6;d=numel(theta0);D=s*X;
H=eye(d)/P0+D.'*D;h=theta0/(s*P0)+D.'*y;
if recur
    P=P0*eye(d);beta=theta0/s;
    for k=1:numel(y)
        x=D(k,:).';w=P*x;den=1+x.'*w;beta=beta+w*(y(k)-x.'*beta)/den;P=P-w*w.'/den;P=(P+P.')/2;
    end
    assert(max(abs(beta-H\h))<2e-5);
end
[theta,~]=project_box(H,h,H\h,[.01;1e-5;repmat(1e-6,d-2,1)]/s,[1/3;.5;ones(d-2,1)]/s);th=s*theta;
end
function p=pack(th,tau)
p=[1/th(1),th(2),reshape([th(3:end).';tau],1,[])];
end
function [q,sv,si,score,nis]=choose_covariance(a,p,tune,n,qs,ss,is)
score=Inf;q=0;sv=1;si=1;nis=NaN;m=tune(1:n);v=a.v(1:n);
for sigma=ss
    for noise=is
        for qj=qs
            z=kalman_filter_RC(a.i(1:n),v,a.dt,p,a.mask(1:n),qj,sigma^2,noise,5);
            S=z.innovation_variance(m);e=v(m)-z.prior(m);obj=.5*mean(log(S)+e.^2./S);
            if obj<score,score=obj;q=qj;sv=sigma;si=noise;nis=mean(e.^2./S);end
        end
    end
end
end
function q=choose_q(a,p,m,qs)
n=find(m,1,'last');best=Inf;q=qs(1);
for qj=qs
    z=kalman_filter_RC(a.i(1:n),a.v(1:n),a.dt,p,a.mask(1:n),qj,1,1,5);
    e=rmse(z.prior,a.v(1:n),m(1:n));if e<best,best=e;q=qj;end
end
end
function [row,za,zb,ua,ub]=row_metrics(a,b,p,hold,pa,pb,q,sv,si,family,m,pole,nll,nis)
ua=ground_truth_3RC_voltage(a.i,a.dt,p,a.v(1),'terminal');ub=ground_truth_3RC_voltage(b.i,b.dt,p,b.v(1),'terminal');
za=kalman_filter_RC(a.i,a.v,a.dt,p,a.mask,q,sv^2,si,5);zb=kalman_filter_RC(b.i,b.v,b.dt,p,b.mask,q,sv^2,si,5);
ma=hold;mb=b.mask;ea=a.v-za.prior;eb=b.v-zb.prior;
row=struct('family',family,'order',m,'parameters',strjoin(string(p),';'),'pole_inner_rmse',pole,'nll',nll,'inner_nis',nis,'q',q,'sigma_v',sv,'sigma_i',si,'a_openloop',rmse(ua.v,a.v,ma),'a_prior',rmse(za.prior,a.v,ma),'a_post',rmse(za.posterior,a.v,ma),'a_nis',mean(ea(ma).^2./za.innovation_variance(ma)),'a_persistence',rmse(pa,a.v,ma),'b_openloop',rmse(ub.v,b.v,mb),'b_prior',rmse(zb.prior,b.v,mb),'b_post',rmse(zb.posterior,b.v,mb),'b_nis',mean(eb(mb).^2./zb.innovation_variance(mb)),'b_persistence',rmse(pb,b.v,mb),'b_charge_prior',rmse(zb.prior,b.v,mb&b.i<0),'b_nonnegative_prior',rmse(zb.prior,b.v,mb&b.i>=0));
end
function p=persistence(a)
p=zeros(size(a.v));last=a.v(1);for k=1:numel(p),p(k)=last;if a.mask(k),last=a.v(k);end;end
end
function x=rmse(a,b,m)
x=sqrt(mean((a(m)-b(m)).^2));
end
