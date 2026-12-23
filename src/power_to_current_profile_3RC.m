function out=power_to_current_profile_3RC(P,dt,p,vc0,limits,vp0)
% Single-state DC terminal-power simulation; constraints are on main capacitor state.
% limits=[Vmin Vmax Imax]. SPDX-License-Identifier: MIT
if nargin<5, limits=[20 390 120]; end
P=P(:);p=p(:).';n=numel(P);R=p(3:2:end);tau=p(4:2:end);m=numel(R);
if nargin<6,vp0=zeros(1,m);end
assert(n>=2 && all(isfinite(P)) && isfinite(dt) && dt>0 && ...
    numel(p)>=2 && mod(numel(p),2)==0 && all(isfinite(p)) && all(p>0));
assert(numel(limits)==3 && all(isfinite(limits)) && limits(1)>0 && limits(2)>limits(1) && limits(3)>0);
assert(isfinite(vc0) && vc0>=limits(1) && vc0<=limits(2) && numel(vp0)==m && all(isfinite(vp0)));
x=zeros(n,m+1);x(1,:)=[vc0 vp0(:).']; I=zeros(n,1);V=I;
a=exp(-dt./tau);b=R.*(-expm1(-dt./tau));
for k=1:n
    vc=x(k,1);v0=vc-sum(x(k,2:end));assert(v0>0,'Nonpositive dynamic voltage');
    d=v0^2-4*p(2)*P(k);
    if d<0, req=v0/(2*p(2)); else, req=2*P(k)/(v0+sqrt(d)); end
    lo=max(-limits(3),(vc-limits(2))*p(1)/dt);
    hi=min([limits(3),(vc-limits(1))*p(1)/dt,v0/(2*p(2))]);
    I(k)=max(lo,min(hi,req));V(k)=v0-p(2)*I(k);
    if k<n
        x(k+1,1)=vc-dt*I(k)/p(1);
        x(k+1,2:end)=a.*x(k,2:end)+b.*I(k);
    end
end
actual=V.*I;out=struct('v',V,'vc',x(:,1),'vp',x(:,2:end),'i',I,'power',actual,...
    'command',P,'unmet',P-actual,'saturated',abs(P-actual)>1e-6+1e-8*abs(P),...
    'energy_wh',.5*p(1)*x(:,1).^2/3600,'soe_pct',100*(x(:,1).^2-limits(1)^2)/(limits(2)^2-limits(1)^2));
end
