function X=rls_regressors(i,dt,tau)
% Exact current-only regression for zero initial polarization.
% y(k)=Vt(0)-Vt(k)=X(k,:)*[1/C;Rs;Rp1;...].
% Q(0)=0; z_j(0)=0; z_j(k+1)=a_j*z_j(k)+(1-a_j)*i(k).
% SPDX-License-Identifier: MIT
i=i(:);tau=tau(:).';n=numel(i);
assert(n>=2&&all(isfinite(i))&&isscalar(dt)&&isfinite(dt)&&dt>0&&all(tau>0));
Q=[0;cumsum(i(1:end-1))]*dt;X=[Q i-i(1)];
for j=1:numel(tau)
    a=exp(-dt/tau(j));b=-expm1(-dt/tau(j));
    X(:,2+j)=filter(b,[1 -a],[0;i(1:end-1)]);
end
end
