function test_rls
% Verify RLS regression, full excitation, parameter recovery and holdout isolation.
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);
tau=[.0027777 57.797688 241.273];p=[17.6 .031 .0197 tau(1) .000578 tau(2) .905 tau(3)];
dt=.2; t=(0:5000)'*dt;i=20*sin(t/17)+13*sin(t/101)+10*sin(t/2);
s=ground_truth_3RC_voltage(i,dt,p,320,'capacitor');
r=struct('i',i,'v',s.v,'dt',dt,'mask',[false;true(numel(i)-1,1)]);
X=rls_regressors(i,dt,tau);
assert(max(abs(X*[1/p(1);p(2);p(3:2:end).']-(s.v(1)-s.v)))<1e-9);
tf=(0:800)'*.0005;ifast=40*sin(100*tf)+15*sin(300*tf);
sf=ground_truth_3RC_voltage(ifast,.0005,p,320,'capacitor');
rf=struct('i',ifast,'v',sf.v,'dt',.0005,'mask',[false;true(numel(ifast)-1,1)]);
[f,b]=identify_RC_models_from_3RC_data([r rf],tau,'bic');
assert(isequal([f.order],0:3),'Expected one fit per RC order');
assert(isequal(arrayfun(@(z)numel(z.subset_scores),f),[1 3 3 1]),'Candidate counts disagree');
u=ground_truth_3RC_voltage(i,dt,f(1).p,s.v(1),'terminal');
assert(isequal(size(u.vp),[numel(i),0]) && numel(u.v)==numel(i));
assert(b.order==3&&f(4).rmse<1e-4&&all(f(4).p>0),'Synthetic RLS recovery failed');
cut=floor(.6*numel(i));r.mask(cut+1:end)=false;
q=r;q.v(cut+1:end)=q.v(cut+1:end)+100;
[f1,~]=identify_RC_models_from_3RC_data(r,tau,'bic');
[f2,~]=identify_RC_models_from_3RC_data(q,tau,'bic');
for k=1:4,assert(isequal(f1(k).p,f2(k).p),'Validation voltage leaked into RLS');end
disp('RLS regression, identification and holdout isolation tests passed.');
end
