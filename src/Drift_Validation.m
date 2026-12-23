function report=Drift_Validation(fileA,fileB,outdir)
% Investigate current bias, initial polarization, and C(V) with nested A
% calibration. B is not used for model/parameter selection. RLS-KF baseline
% remains unchanged; corrected models use bounded nonlinear least squares.
% SPDX-License-Identifier: MIT
if nargin<3,outdir='generated_drift';end
if ~isfolder(outdir),mkdir(outdir);end
addpath(fullfile(fileparts(mfilename('fullpath')),'matlab_helpers'));
a=read_supercap_experiment(fileA,.2);b=read_supercap_experiment(fileB,.2);
assert(a.raw_rows==638525&&b.raw_rows==1411244,'Use the specified A and B records');
n=numel(a.t);idx=(1:n)';c40=floor(.4*(n-1))+1;c60=floor(.6*(n-1))+1;
fit=a.mask&idx<=c40;tune=a.mask&idx>c40&idx<=c60;cal=a.mask&idx<=c60;val=a.mask&idx>c60;
af=trim(a,c40);ac=trim(a,c60);tau=[.0197*.141 .000578*99996 .905*266.6];rp=[.0197 .000578 .905];
names=["Constant C","Offset only","Initial polarization only","Voltage-dependent C","Offset + voltage-dependent C","All three corrections"];
opts=logical([0 0 0;1 0 0;0 0 1;0 1 0;1 1 0;1 1 1]);rows=cell(1,0);params=cell(6,1);
for j=1:6
    fprintf('Correction %d of 6: %s\n',j,char(names(j)));
    p=fit_correction(af,fit(1:c40),tau,rp,opts(j,:),[]);
    pp=fit_correction(ac,cal(1:c60),tau,rp,opts(j,:),p);
    rows{j}=make_row(names(j),3,tau,pp,err(a,p,tune,tau),a,b,cal,val);
    params{j}=pp;
end
rows=[rows{:}];
[~,best]=min([rows.inner_tune]);assert(best==5,'Expected selected hypothesis');
orderRows=cell(1,0);
for m=0:2
    if m==0,sets=zeros(1,0);else,sets=nchoosek(1:3,m);end
    ee=Inf;jbest=1;initial=[];
    for j=1:size(sets,1)
        ind=sets(j,:);tt=tau(ind);rr=rp(ind);
        p=fit_correction(af,fit(1:c40),tt,rr,opts(best,:),[]);
        e=err(a,p,tune,tt);if e<ee,ee=e;jbest=j;initial=p;end
    end
    ind=sets(jbest,:);tt=tau(ind);rr=rp(ind);
    pp=fit_correction(ac,cal(1:c60),tt,rr,opts(best,:),initial);
    orderRows{m+1}=make_row(names(best),m,tt,pp,ee,a,b,cal,val);
end
orderRows{4}=rows(best);
orderRows=[orderRows{:}];
report.ablation=struct2table(rows);report.orders=struct2table(orderRows);
writetable(report.ablation,fullfile(outdir,'drift_ablation.csv'));writetable(report.orders,fullfile(outdir,'drift_model_orders.csv'));
report.selected=names(best);report.parameters=params{best};report.tau=tau;
u=nonlinear_voltage_replay(b.i,b.dt,b.v(1),params{best},tau);
u0=nonlinear_voltage_replay(b.i,b.dt,b.v(1),params{1},tau);
uall=nonlinear_voltage_replay(b.i,b.dt,b.v(1),params{6},tau);
k=b.mask(1:end-1)&b.mask(2:end);
[net,dis,ch]=energy(b.v.*b.i,k,b.dt);
[net1,dis1,ch1]=energy(u.v.*b.i,k,b.dt);
[net2,dis2,ch2]=energy(u.v.*u.i_eff,k,b.dt);
report.energy=table(["Measured voltage and recorded current";"Simulated voltage and recorded current";"Simulated voltage and corrected current"],[net;net1;net2],[dis;dis1;dis2],[ch;ch1;ch2], 'VariableNames',{'case','net_wh','discharge_wh','charge_wh'});
writetable(report.energy,fullfile(outdir,'terminal_energy_comparison.csv'));
assert(all([sum(fit),sum(tune),sum(cal),sum(val),sum(b.mask)]==[1081 543 1624 1077 6071]));
assert(abs(rows(best).a_val_rmse-1.36956)<.015 && abs(rows(best).b_rmse-8.07689)<.1,'Corrected-model targets disagree');
assert(abs(rows(6).b_rmse-4.79945)<.15);
assert(max(abs([rows.a_val_rmse]-[5.9007245 5.3055207 5.9007247 5.5455590 1.3695648 1.2118347]))<.02);
assert(max(abs([rows.b_rmse]-[29.9781205 24.6203850 29.9781204 29.6534983 8.0768894 4.7994454]))<.15);
assert(max(abs([orderRows.b_rmse]-[9.7083773 9.8893746 9.2739539 8.0768894]))<.15);
assert(abs(net+66.08619)<.001 && abs(net1+64.82457)<.2);
v=b.v;v(~b.mask)=NaN;
f=figure('Color','w','Position',[100 100 850 740]);tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
nexttile;plot(b.t,v,'k',b.t,u0.v,'--',b.t,u.v,'-.',b.t,uall.v,':','LineWidth',1.2);ylabel('Voltage (V)');title('(a) Independent B: open-loop prediction');legend('Measured','Constant C','Selected correction','All three (sensitivity)','Location','best');grid on
nexttile;plot(b.t,u0.v-v,'--',b.t,u.v-v,'-.',b.t,uall.v-v,':','LineWidth',1.2);ylabel('Error (V)');title('(b) Open-loop voltage residuals');legend('Constant C','Selected correction','All three','Location','best');grid on
nexttile;plot(b.t,100*(u.c_diff/params{best}(1)-1),'LineWidth',1.2);ylabel('Change in C (%)');xlabel('Elapsed time (s)');title('(c) Selected effective capacitance variation');grid on
exportgraphics(f,fullfile(outdir,'Figure_9.pdf'),'ContentType','vector');exportgraphics(f,fullfile(outdir,'Figure_9.png'),'Resolution',600);
save(fullfile(outdir,'drift_report.mat'),'report');disp(report.ablation);disp(report.orders);disp(report.energy);
end
function r=trim(r,n)
for f={'t','i','v','mask'}
 name=f{1};values=r.(name);r.(name)=values(1:n);
end
end
function e=err(r,p,mask,tau)
% Score the candidate with the same current-driven replay used for fitting.
u=nonlinear_voltage_replay(r.i,r.dt,r.v(1),p,tau);
if ~u.valid, e=Inf; return; end
e=sqrt(mean((u.v(mask)-r.v(mask)).^2));
end
function row=make_row(name,m,tau,p,tune,a,b,cal,val)
u=nonlinear_voltage_replay(a.i,a.dt,a.v(1),p,tau);z=nonlinear_voltage_replay(b.i,b.dt,b.v(1),p,tau);
av=u.v(val)-a.v(val);bv=z.v(b.mask)-b.v(b.mask);
row=struct('case',name,'order',m,'tau_s',string(mat2str(tau,12)),'parameters',strjoin(string(p),';'),...
    'inner_tune',tune,'a_cal_rmse',sqrt(mean((u.v(cal)-a.v(cal)).^2)),...
    'a_val_rmse',sqrt(mean(av.^2)),'b_rmse',sqrt(mean(bv.^2)),'b_mae',mean(abs(bv)),...
    'b_bias',mean(bv),'b_max_error',max(abs(bv)));
end
function [net,dis,ch]=energy(p,k,dt)
w=(p(1:end-1)+p(2:end))*dt/7200;w=w(k);
net=sum(w);dis=sum(max(w,0));ch=-sum(min(w,0));
end
