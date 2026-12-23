function p=fit_correction(r,mask,tau,rp,opt,firstStart)
% Bounded multistart fit shared by both laboratory protocols.
m=numel(tau);lo=[5 1e-5 1e-6*ones(1,m) -3 -.55 0];hi=[40 .3 ones(1,m) 3 .55 1];active=[true(1,m+2) opt];
base=[17.6 .031 rp 0 0 0];
starts=[base;15.6 .045 .005*ones(1,m) 0 0 .5;20 .03 .05*ones(1,m) .3 .2 .25];
if ~isempty(firstStart),starts=[firstStart(:).';starts];end
best=Inf;p=base;
for j=1:size(starts,1)
    [obj,z]=bounded_lm(@(x)residual(r,mask,decode(x,base,active),tau),starts(j,active),lo(active),hi(active),180);
    if obj<best,best=obj;p=decode(z,base,active);end
end
end
function p=decode(z,p,active)
p(active)=z;
end
function e=residual(r,mask,p,tau)
out=nonlinear_voltage_replay(r.i,r.dt,r.v(1),p,tau);
if ~out.valid,e=1e4*ones(sum(mask),1);else,e=out.v(mask)-r.v(mask);end
end
