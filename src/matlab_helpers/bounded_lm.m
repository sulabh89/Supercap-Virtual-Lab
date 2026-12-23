function [obj,p] = bounded_lm(fun,p0,lo,hi,maxiter)
% Deterministic bounded damped Gauss-Newton in normalized coordinates.
% Finite-difference Jacobian; projected active-set steps. Base MATLAB.
% SPDX-License-Identifier: MIT
if nargin<5,maxiter=180;end
p0=p0(:);lo=lo(:);hi=hi(:);scale=hi-lo;
assert(all(scale>0)&&numel(p0)==numel(lo));x=max(0,min(1,(p0-lo)./scale));
call=@(z)fun(lo+scale.*z);
e=call(x);e=e(:);obj=mean(e.^2);damp=1e-3;n=numel(x);N=numel(e);stall=0;
for iter=1:maxiter
    J=zeros(N,n);
    for j=1:n
        l=x;h=x;l(j)=max(0,x(j)-1e-5);h(j)=min(1,x(j)+1e-5);
        dh=call(h);dl=call(l);J(:,j)=(dh(:)-dl(:))/(h(j)-l(j));
    end
    g=J.'*e/N;H=J.'*J/N;active=(x<=1e-10 & g>0)|(x>=1-1e-10 & g<0);free=~active;
    if ~any(free)||max(abs(g(free)))<1e-8,break,end
    ok=false;
    for trial=1:18
        hf=H(free,free);dd=max(diag(hf),1e-8);step=zeros(n,1);
        step(free)=-(hf+damp*diag(dd))\g(free);
        xx=max(0,min(1,x+step));ee=call(xx);ee=ee(:);ss=mean(ee.^2);
        if ss<obj-1e-13*max(1,obj)
            delta=obj-ss;x=xx;e=ee;obj=ss;damp=max(damp/3,1e-10);ok=true;
            if delta<1e-11*max(1,obj),stall=stall+1;else,stall=0;end
            break
        end
        damp=damp*10;if damp>1e12,break,end
    end
    if ~ok||stall>=3,break,end
end
p=lo+scale.*x;
end
