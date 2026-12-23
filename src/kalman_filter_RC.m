function out=kalman_filter_RC(I,V,dt,p,valid,q,R,sigmaI,sigmaPol)
% Linear state-space KF with frozen RLS coefficients.
% I: signed terminal current, V: n-by-L voltage observations (one or more trials).
% q: main-voltage diffusion [V^2/s], R: voltage variance [V^2].
% sigmaI: equivalent interval current uncertainty [A];
% sigmaPol: initial polarization uncertainty expressed as current [A].
% Both may be zero for a deterministic-state limiting case.
% SPDX-License-Identifier: MIT
I=I(:);valid=logical(valid(:));p=p(:).';n=numel(I);
if isvector(V),V=V(:);end
L=size(V,2);
assert(n>=2&&size(V,1)==n&&numel(valid)==n&&all(isfinite(I))&&all(isfinite(V(1,:))));
assert(isscalar(dt)&&isfinite(dt)&&dt>0&&numel(p)>=2&&mod(numel(p),2)==0&&all(isfinite(p))&&all(p>0));
assert(isscalar(q)&&isfinite(q)&&q>=0&&isscalar(R)&&isfinite(R)&&R>0);
assert(isscalar(sigmaI)&&isfinite(sigmaI)&&sigmaI>=0&&isscalar(sigmaPol)&&isfinite(sigmaPol)&&sigmaPol>=0);
assert(all(isfinite(V(valid,:)),'all'),'Marked-valid voltage values must be finite');
rp=p(3:2:end);tau=p(4:2:end);m=numel(rp);
a=exp(-dt./tau);b=rp.*(-expm1(-dt./tau));
F=diag([1 a]);B=[-dt/p(1);b(:)];H=[1 -ones(1,m)];J=eye(m+1);
Q=sigmaI^2*(B*B.');Q(1,1)=Q(1,1)+q*dt;
P=diag([1 (sigmaPol*rp).^2]);x=[V(1,:)+p(2)*I(1);zeros(m,L)];
prior=NaN(n,L);posterior=prior;innovation=prior;innovationVariance=NaN(n,1);
Vc=zeros(n,L);Vp=zeros(n,m,L);variance=zeros(n,m+1);gain=zeros(n,m+1);
prior(1,:)=V(1,:);posterior(1,:)=V(1,:);Vc(1,:)=x(1,:);variance(1,:)=diag(P).';
for k=2:n
    x=F*x+B*I(k-1);P=F*P*F.'+Q;
    prior(k,:)=H*x-p(2)*I(k);S=H*P*H.'+R;innovationVariance(k)=S;
    if valid(k)
        innovation(k,:)=V(k,:)-prior(k,:);K=P*H.'/S;
        x=x+K*innovation(k,:);
        M=J-K*H;P=M*P*M.'+R*(K*K.');P=(P+P.')/2;
        gain(k,:)=K.';
    end
    posterior(k,:)=H*x-p(2)*I(k);Vc(k,:)=x(1,:);
    if m>0,Vp(k,:,:)=reshape(x(2:end,:),1,m,L);end
    variance(k,:)=diag(P).';
end
out=struct('prior',prior,'posterior',posterior,'vc',Vc,'vp',Vp,...
    'soe',100*(Vc.^2-20^2)/(390^2-20^2),'energy_wh',.5*p(1)*Vc.^2/3600,...
    'variance',variance,'innovation',innovation,'innovation_variance',innovationVariance,...
    'gain',gain,'Q',Q,'R',R,'P_final',P);
end
