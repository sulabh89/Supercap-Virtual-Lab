function [fits,best] = identify_RC_models_from_3RC_data(records,tauDict,criterion,prior)
% Conditional recursive least squares for 0-3 RC models.
% tauDict: specified positive branch time constants (seconds), sorted.
% prior: [C0 Rs0 Rp0_1 Rp0_2 Rp0_3], in increasing tau order.
% The branch poles are FIXED; RLS estimates 1/C, Rs and Rp. A final box
% projection in the information metric enforces positive parameters.
% No Optimization Toolbox is required. SPDX-License-Identifier: MIT
addpath(fullfile(fileparts(mfilename('fullpath')),'matlab_helpers'));
if nargin<2 || isempty(tauDict),tauDict=sort([.0197*.141 .905*266.6 5.78e-4*99996]);end
if nargin<3,criterion='bic';end
if nargin<4,prior=[20 .05 .05 .05 .05];end
tauDict=tauDict(:).';prior=prior(:).';
assert(numel(tauDict)==3&&all(isfinite(tauDict))&&all(tauDict>0)&&all(diff(tauDict)>0));
assert(numel(prior)==5&&all(isfinite(prior))&&all(prior>0));
assert(any(strcmp(criterion,{'rmse','aic','bic'})));
% Allocate using the first complete result, including its field names.
for m=0:3
    if m==0,subsets=zeros(1,0);else,subsets=nchoosek(1:3,m);end
    nCandidates=size(subsets,1);
    for j=1:nCandidates
        idx=subsets(j,:);tau=tauDict(idx);
        theta0=[1/prior(1) prior(2) prior(2+idx)].';
        [X,y]=regression_records(records,tau);
        f=fit_rls(X,y,tau,theta0);
        f.indices=idx;
        if j==1
            candidates=repmat(f,1,nCandidates);
        else
            candidates(j)=f;
        end
    end
    [~,j]=min([candidates.(criterion)]);
    fit=candidates(j);fit.subset_scores=rmfield(candidates,{'p','theta','unconstrained_theta','rls_information_agreement','active_bounds'});
    if m==0
        fits=repmat(fit,1,4);
    else
        fits(m+1)=fit;
    end
end
[~,j]=min([fits.(criterion)]);best=fits(j);
end

function [X,y]=regression_records(records,tau)
X=[];y=[];
for j=1:numel(records)
    r=records(j);i=r.i(:);v=r.v(:);
    assert(numel(i)==numel(v)&&numel(r.mask)==numel(i)&&r.dt>0);
    phi=rls_regressors(i,r.dt,tau);sel=logical(r.mask(:));sel(1)=false;
    X=[X;phi(sel,:)];y=[y;v(1)-v(sel)]; %#ok<AGROW>
end
assert(size(X,1)>size(X,2)&&all(isfinite(X(:)))&&all(isfinite(y)));
end

function f=fit_rls(X,y,tau,theta0)
% Scaled regression: theta = 0.05 * beta, x = 0.05 * phi.
% lambda=1: time-invariant coefficient estimation, not continued adaptation.
d=numel(theta0);s=.05;lambda=1;P0=1e6;beta=theta0/s;
P=P0*eye(d);H=eye(d)/P0;h=H*beta;
for k=1:numel(y)
    x=s*X(k,:).';w=P*x;den=lambda+x.'*w;
    assert(den>0&&isfinite(den),'Nonpositive RLS innovation denominator');
    beta=beta+w*(y(k)-x.'*beta)/den;
    P=(P-w*w.'/den)/lambda;P=(P+P.')/2;
    % Information-form recursion, equivalent to inverse covariance. It provides
    % a cross-check and the metric for the final physical-box projection.
    H=lambda*H+x*x.';h=lambda*h+x*y(k);
end
informationBeta=H\h;
agreement=max(abs(beta-informationBeta));
assert(agreement<2e-5,'Covariance/information RLS estimates disagree');
% Numerical limits expressed in linearly identified coordinates.
lo=[.01;1e-5;1e-6*ones(d-2,1)]/s;
hi=[1/3;.5;ones(d-2,1)]/s;
[b,active]=project_box(H,h,informationBeta,lo,hi);theta=s*b;
R=theta(3:end).';p=[1/theta(1),theta(2)];if ~isempty(tau),p=[p,reshape([R;tau],1,[])];end
e=X*theta-y;N=numel(e);k=d;ll=N*log(max(mean(e.^2),1e-24));
f=struct('order',d-2,'p',p,'theta',theta,'unconstrained_theta',s*informationBeta,...
  'active_bounds',active,'rmse',sqrt(mean(e.^2)),'mae',mean(abs(e)),'max_error',max(abs(e)),...
  'aic',ll+2*k,'bic',ll+k*log(N),'n',N,'rls_information_agreement',agreement);
end

