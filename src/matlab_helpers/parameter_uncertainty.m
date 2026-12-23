function T=parameter_uncertainty(records,fit,tau,prior,label)
% Unit-column-norm singular-value condition number and block-wild residual
% perturbation. Conditional exploratory intervals, not unconditional CIs.
% 200 replicates, 50 consecutive scored samples/block in each record.
% lambda=1 information-form RLS is algebraically equivalent to the
% penalized least-squares objective; reuse its unchanged information matrix.
X=[];y=[];
for j=1:numel(records)
    r=records(j);sel=logical(r.mask(:));sel(1)=false;
    A=rls_regressors(r.i,r.dt,tau);
    X=[X;A(sel,:)];y=[y;r.v(1)-r.v(sel)]; %#ok<AGROW>
end
sv=svd(X./sqrt(sum(X.^2,1)),0);condNumber=sv(1)/sv(end);
theta=fit.theta(:);err=y-X*theta;err=err-mean(err);
s=.05;A=s*X;H=A.'*A+eye(5)/1e6;h0=prior(:)/s/1e6;
lo=[.01;1e-5;1e-6;1e-6;1e-6]/s;hi=[1/3;.5;1;1;1]/s;
B=200;block=50;state=2026;est=zeros(B,5);
for b=1:B
    w=zeros(numel(y),1);cursor=0;
    for j=1:numel(records)
        n=sum(records(j).mask(2:end));
        for k=1:block:n
            state=mod(16807*state,2147483647);
            len=min(block,n-k+1);w(cursor+(1:len))=2*(state<1073741824)-1;
            cursor=cursor+len;
        end
    end
    yy=X*theta+err.*w;h=A.'*yy+h0;
    [u,~]=project_box(H,h,H\h,lo,hi);th=s*u;
    est(b,:)=[1/th(1),th(2:end).'];
end
values=[1/theta(1),theta(2:end).'];names=["C_F","Rs_ohm","Rp_fast_ohm","Rp_intermediate_ohm","Rp_slow_ohm"];
for j=1:5
    a=linear_quantile(est(:,j),[.025 .5 .975]);
    lower=NaN;if j>=3,lower=mean(est(:,j)<=1e-6+1e-10);end
    rows(j)=struct('dataset',string(label),'condition_number',condNumber,'n',numel(y),'parameter',names(j),...
        'estimate',values(j),'p025',a(1),'median',a(2),'p975',a(3),'lower_bound_fraction',lower); %#ok<AGROW>
end
T=struct2table(rows);
end
