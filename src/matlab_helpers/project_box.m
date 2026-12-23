function [u,active]=project_box(H,h,x,lo,hi)
% Enumerate bound/free statuses (at most 3^5). Solve each free subproblem.
% Select feasible minimum of the covariance-weighted projection objective.
if all(x>=lo)&&all(x<=hi),u=x;active=false;return;end
n=numel(x);best=Inf;u=[];active=true;
for q=0:3^n-1
    status=mod(floor(q./3.^(0:n-1)),3)-1;
    free=status==0;fix=~free;
    z=zeros(n,1);z(status==-1)=lo(status==-1);z(status==1)=hi(status==1);
    if any(free),z(free)=H(free,free)\(h(free)-H(free,fix)*z(fix));end
    if any(z<lo-1e-10)||any(z>hi+1e-10),continue;end
    objective=(z-x).'*H*(z-x);
    if objective<best,best=objective;u=z;end
end
assert(~isempty(u),'No feasible box projection');
end
