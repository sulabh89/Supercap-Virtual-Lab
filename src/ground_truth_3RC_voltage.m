function out = ground_truth_3RC_voltage(I,dt,p,initial,mode,vp0,bounds)
% Exact piecewise-constant-current simulation. SI units; positive discharge.
% p = [C Rs Rp1 tau1 ...]; mode = 'capacitor' or 'terminal'.
% SPDX-License-Identifier: MIT
I=I(:); p=p(:).'; n=numel(I); R=p(3:2:end); tau=p(4:2:end); m=numel(R);
assert(n>=2 && isfinite(dt) && dt>0 && all(isfinite(I)) && ...
    mod(numel(p),2)==0 && numel(p)>=2 && all(isfinite(p)) && all(p>0));
if nargin<6 || isempty(vp0), vp0=zeros(1,m); end
if nargin<7, bounds=[20 390]; end
assert(numel(bounds)==2 && all(isfinite(bounds)) && bounds(1)>0 && bounds(2)>bounds(1));
assert(numel(vp0)==m && all(isfinite(vp0)) && isscalar(initial) && isfinite(initial));
if strcmp(mode,'terminal')
    vc0=initial+p(2)*I(1)+sum(vp0);
elseif strcmp(mode,'capacitor')
    vc0=initial;
else
    error('mode must be terminal or capacitor');
end
Vc=vc0-[0;cumsum(I(1:end-1))]*dt/p(1);
Vp=zeros(n,m);
a=exp(-dt./tau); b=R.*(-expm1(-dt./tau));
% Filter is algebraically the same ZOH recurrence, vectorized over time.
for j=1:m
    Vp(:,j)=filter(b(j),[1 -a(j)],[0;I(1:end-1)],vp0(j));
end
V=Vc-sum(Vp,2)-p(2)*I;
out=struct('v',V,'vc',Vc,'vp',Vp,'i',I,'power',V.*I,'energy_wh',.5*p(1)*Vc.^2/3600,'soe_pct',100*(Vc.^2-bounds(1)^2)/(bounds(2)^2-bounds(1)^2));
end
