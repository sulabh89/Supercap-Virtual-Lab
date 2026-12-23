function test_simulator
% Basic MATLAB verification, including analytic step and shared trajectory.
p=[17.6 .031 .0197 (.0197*.141) .905 (.905*266.6) 5.78e-4 (5.78e-4*9.9996e4)];dt=.2;I=30*ones(101,1);t=(0:100)'*dt;
s=ground_truth_3RC_voltage(I,dt,p,300,'capacitor');
expected=300-t*30/p(1)-p(2)*30;
for k=3:2:numel(p),expected=expected-p(k)*30*(1-exp(-t/p(k+1)));end
assert(max(abs(s.v-expected))<1e-9);
q=power_to_current_profile_3RC([1e9*ones(101,1);-1e9*ones(501,1)],dt,p,39);
assert(all(abs(q.i)<=120+1e-9)&&min(q.vc)>=20-1e-9&&max(q.vc)<=390+1e-9);
replay=ground_truth_3RC_voltage(q.i,dt,p,39,'capacitor');assert(max(abs(replay.v-q.v))<1e-8);
assert(max(abs(state_of_energy([20 390])-[0 100]))<1e-10);
r=struct('i',I,'v',s.v,'dt',dt,'mask',[false;true(numel(I)-1,1)]);
e=reconstruct_soe(r,p);assert(e.rmse_pp<1e-9);
assert(abs(p(4)-.0027777)<1e-12 && abs(p(6)-241.273)<1e-9 && abs(p(8)-57.797688)<1e-9);
% Prescribed-current mode must not clamp measured inputs.
u=ground_truth_3RC_voltage([180;180;0],.2,p,300,'capacitor');assert(u.i(1)==180);
disp('MATLAB analytic, constraint and SoE tests passed.');
end
