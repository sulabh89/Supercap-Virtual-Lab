function report=validate_independent_energy(referenceFile,t,energyWh)
% Optional comparison against an independently measured MAIN-CAPACITOR
% stored-energy reference. CSV columns: time_s, energy_wh.
% Do not supply terminal power integral or voltage-derived model energy.
% SPDX-License-Identifier: MIT
q=readtable(referenceFile);
assert(all(ismember({'time_s','energy_wh'},q.Properties.VariableNames)),'Expected time_s,energy_wh');
t=t(:);energyWh=energyWh(:);assert(numel(t)==numel(energyWh)&&all(diff(t)>0));
assert(all(isfinite(q.time_s))&&all(isfinite(q.energy_wh))&&all(diff(q.time_s)>0));
assert(all(q.time_s>=t(1)&q.time_s<=t(end))&&height(q)>=2,'Reference must overlap simulator time interval');
y=interp1(t,energyWh,q.time_s,'linear');e=y-q.energy_wh;
report=struct('n',numel(e),'rmse_wh',sqrt(mean(e.^2)),'mae_wh',mean(abs(e)),'bias_wh',mean(e),...
  'comparison',table(q.time_s,q.energy_wh,y,e,'VariableNames',{'time_s','measured_energy_wh','simulated_energy_wh','residual_wh'}));
end
