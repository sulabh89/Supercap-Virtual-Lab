function report = Run_Order_Study()
% Compare corrections separately for each order on the optional A/B records.
% Output includes a frozen-parameter branch removal test on B.
% SPDX-License-Identifier: MIT
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'),fullfile(root,'src','matlab_helpers'));
out = fullfile(root,'generated','order_study');
if ~isfolder(out), mkdir(out); end
fileA = fullfile(root,'data','experiment_A_200ms.csv');
fileB = fullfile(root,'data','experiment_B_200ms.csv');
assert(isfile(fileA) && isfile(fileB),'Restore the laboratory records under data/.');
a = read_compact_experiment(fileA,.2);
n = numel(a.t);
first = floor(.4*(n-1))+1;
last = floor(.6*(n-1))+1;
idx = (1:n)';
tune = a.mask & idx>first & idx<=last;
test = a.mask & idx>last;
train = prefix(a,first);
cal = prefix(a,last);
tau = [.0197*.141 .000578*99996 .905*266.6];
rp = [.0197 .000578 .905];
% Columns activate current bias, C(V) slope and initial polarization.
options = logical([0 0 0;1 0 0;0 0 1;0 1 0;1 1 0;1 1 1]);
selected = cell(4,1);
candidates=cell(1,0);
for order = 0:3
    fprintf('Selecting corrections for %d-RC on record A...\n',order);
    if order==0, sets=zeros(1,0); else, sets=nchoosek(1:3,order); end
    best = Inf;
    for j = 1:size(sets,1)
        ix = sets(j,:);
        for opt = 1:size(options,1)
            if order==0 && options(opt,3), continue; end
            p = fit_correction(train,train.mask,tau(ix),rp(ix),options(opt,:),[]);
            e = score(cal,tune(1:last),p,tau(ix));
            candidates{end+1}= struct('order',order,'option',opt, ...
                'poles',string(mat2str(tau(ix),12)),'tune_V',e); %#ok<AGROW>
            if e<best
                best=e; whichSet=ix; choice=opt; initial=p;
            end
        end
    end
    assert(isfinite(best),'No feasible fit on the tuning interval.');
    t = tau(whichSet);
    p = fit_correction(cal,cal.mask,t,rp(whichSet),options(choice,:),initial);
    selected{order+1} = struct('order',order,'option',choice,'tau',t,'p',p,'tune_V',best);
end
% Read the test record only after all four fits are frozen.
b = read_compact_experiment(fileB,.2);
scores = zeros(4,5);
for k = 1:4
    z = selected{k};
    scores(k,:) = [z.order z.option z.tune_V score(a,test,z.p,z.tau) score(b,b.mask,z.p,z.tau)];
end
report.metrics = array2table(scores,'VariableNames',{'order','option','tune_V','held_A_V','B_V'});
report.candidates = struct2table([candidates{:}]);
report.selected = selected;
z = selected{4};
[~,fullV] = score(b,b.mask,z.p,z.tau);
drop = zeros(3,5);
for j = 1:3
    p = z.p; t = z.tau;
    p(2+j) = []; t(j) = [];
    [err,v] = score(b,b.mask,p,t);
    drop(j,:) = [z.tau(j) z.p(2+j) scores(4,5) err max(abs(v(b.mask)-fullV(b.mask)))];
end
report.removal = array2table(drop,'VariableNames', ...
    {'removed_tau_s','removed_R_ohm','full_RMSE_V','reduced_RMSE_V','max_change_V'});
writetable(report.metrics,fullfile(out,'order_comparison.csv'));
writetable(report.candidates,fullfile(out,'tuning_candidates.csv'));
writetable(report.removal,fullfile(out,'branch_removal.csv'));
save(fullfile(out,'study.mat'),'report');
disp(report.metrics); disp(report.removal);
end

function y = prefix(a,n)
y = struct('i',a.i(1:n),'v',a.v(1:n),'dt',a.dt,'mask',a.mask(1:n));
end

function [e,v] = score(r,mask,p,t)
s = nonlinear_voltage_replay(r.i,r.dt,r.v(1),p,t);
if ~s.valid, e=Inf; v=nan(size(r.i)); return; end
v = s.v;
e = sqrt(mean((v(mask)-r.v(mask)).^2));
end
