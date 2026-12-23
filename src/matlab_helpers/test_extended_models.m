function test_extended_models
% Tests exact charge inversion, limiting constant-C circuit, physical bounds,
% energy conservation for a pure voltage-dependent capacitor and LM.
% SPDX-License-Identifier: MIT
i=[0;20;20;-12;0;0];dt=.2;tau=[.003 50 240];R=[.02 .0006 .9];
p=[17.6 .031 R 0 0 0];u=nonlinear_voltage_replay(i,dt,320,p,tau);
q=ground_truth_3RC_voltage(i,dt,[17.6 .031 reshape([R;tau],1,[])],320,'terminal');
assert(u.valid&&max(abs(u.v-q.v))<1e-10);
p=[17.6 .031 R .4 .1 .5];u=nonlinear_voltage_replay(i,dt,320,p,tau);
assert(u.valid&&abs(u.v(1)-320)<1e-10&&all(u.c_diff>0));
% Exact capacitor charge: F(V_k)+Q/C stays constant.
z=u.vc-200;Q=[0;cumsum(u.i_eff(1:end-1))]*dt;
assert(max(abs(z+.1*z.^2/400+Q/p(1)-(z(1)+.1*z(1)^2/400)))<1e-10);
[obj,x]=bounded_lm(@(z)[z(1)-.3;2*(z(2)-.8)],[.9 .2],[0 0],[1 1]);
assert(obj<1e-12&&max(abs(x-[.3;.8]))<1e-5);
fprintf('Extended circuit and optimization tests passed.\n');
end
