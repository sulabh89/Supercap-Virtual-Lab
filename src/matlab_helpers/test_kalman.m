function test_kalman
% Numerical invariants for a multistate KF.
p=[17.6 .031 .0197 .0027777 .905 241.273 .000578 57.797688];
dt=.2;i=[0;20;20;-10;-10;0;15;0];s=ground_truth_3RC_voltage(i,dt,p,320,'capacitor');
mask=[false;true(7,1)];
z=kalman_filter_RC(i,s.v,dt,p,mask,0,.01,0,0);
assert(max(abs(z.prior-s.v))<1e-10&&max(abs(z.vc-s.vc))<1e-10);
v=s.v;v(5)=v(5)+10;
w=kalman_filter_RC(i,v,dt,p,mask,.1,.01,1,5);
a=kalman_filter_RC(i,s.v,dt,p,mask,.1,.01,1,5);
assert(isequal(w.prior(1:5),a.prior(1:5)),'Same-sample or future voltage leakage');
assert(abs(w.posterior(5)-a.posterior(5))>1&&abs(w.prior(6)-a.prior(6))>1);
assert(any(abs(w.gain(5,2:end))>1e-9),'No polarization correction');
assert(any(abs(w.vp(5,:)-a.vp(5,:))>1e-9),'No branch response to innovation');
both=kalman_filter_RC(i,[v s.v],dt,p,mask,.1,.01,1,5);
assert(max(abs(both.prior(:,1)-w.prior))<1e-10&&max(abs(both.prior(:,2)-a.prior))<1e-10);
mask(5)=false;v(5)=NaN;
b=kalman_filter_RC(i,v,dt,p,mask,.1,.01,1,5);
assert(isfinite(b.prior(5))&&b.posterior(5)==b.prior(5)&&isnan(b.innovation(5)));
assert(all(b.variance(:)>=0)&&norm(b.P_final-b.P_final.','fro')<1e-12);
assert(min(eig(b.P_final))>=-1e-12&&all(isfinite(b.soe)));
z=kalman_filter_RC(i,s.v,dt,p(1:2),mask,0,1,1,5);assert(all(isfinite(z.posterior)));
passed=false;try,kalman_filter_RC(i,s.v,dt,p,mask,-1,1,1,5);catch,passed=true;end;assert(passed);
fprintf('Multistate Kalman invariants verified.\n');
end
