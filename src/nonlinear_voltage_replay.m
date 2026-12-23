function out=nonlinear_voltage_replay(I,dt,V0,p,tau)
% Effective signed current I+b, differential capacitance C(V), optional
% initial polarization eta*Rp*Ieff(1). No measured voltage after initialization.
% p=[C0 Rs Rp1 ... Rpm b alpha eta], tau in seconds.
% C(V)=C0*(1+alpha*(V-200)/200). Exact charge-coordinate inverse.
% SPDX-License-Identifier: MIT
I=I(:);p=p(:).';tau=tau(:).';m=numel(tau);
assert(numel(p)==m+5&&all(isfinite(I))&&all(isfinite(p))&&dt>0&&all(tau>0));
C=p(1);Rs=p(2);R=p(3:m+2);b=p(m+3);alpha=p(m+4);eta=p(m+5);
assert(C>0&&Rs>0&&all(R>0)&&abs(alpha)<=.55&&eta>=0&&eta<=1);
i=I+b;Q=[0;cumsum(i(1:end-1))]*dt;vp0=eta*R*i(1);
vc0=V0+Rs*i(1)+sum(vp0);z0=vc0-200;
u=z0+alpha*z0^2/400-Q/C;disc=1+alpha*u/100;
if any(disc<=0)||any(~isfinite(disc)),out=struct('valid',false);return,end
vc=200+2*u./(1+sqrt(disc));vp=zeros(numel(i),m);
for j=1:m
    a=exp(-dt/tau(j));bb=R(j)*(-expm1(-dt/tau(j)));
    vp(:,j)=filter(bb,[1 -a],[0;i(1:end-1)],vp0(j));
end
v=vc-sum(vp,2)-Rs*i;
E=@(x)C*((1-alpha)*x.^2/2+alpha*x.^3/600)/3600;
out=struct('valid',true,'v',v,'vc',vc,'vp',vp,'i_eff',i,'energy_wh',E(vc),'soe_pct',100*(E(vc)-E(20))/(E(390)-E(20)),...
 'c_diff',C*(1+alpha*(vc-200)/200));
end
