function soe=state_of_energy(vc,bounds)
% Main-capacitor SoE, percent. Do not clip measured-current replay.
% SPDX-License-Identifier: MIT
if nargin<2,bounds=[20 390];end
assert(numel(bounds)==2 && all(isfinite(bounds)) && bounds(1)>0 && bounds(2)>bounds(1));
soe=100*(vc.^2-bounds(1)^2)/(bounds(2)^2-bounds(1)^2);
end
