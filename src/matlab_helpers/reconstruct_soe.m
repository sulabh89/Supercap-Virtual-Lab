function e=reconstruct_soe(q,p)
% Voltage-derived state estimate vs independently propagated main-capacitor state.
% Not a measured SoE signal. Both use same current and model polarization.
% SPDX-License-Identifier: MIT
s=ground_truth_3RC_voltage(q.i,q.dt,p,q.v(1),'terminal');
v_observed=q.v(:)+p(2)*s.i+sum(s.vp,2);
e=struct('observed',state_of_energy(v_observed),'predicted',s.soe_pct,...
    'vc_observed',v_observed,'vc_predicted',s.vc,'valid',logical(q.mask(:)) & (v_observed>=0) & (s.vc>=0));
d=e.predicted(e.valid)-e.observed(e.valid);
e.rmse_pp=sqrt(mean(d.^2)); e.mae_pp=mean(abs(d)); e.bias_pp=mean(d); e.n=numel(d);
end
