function report=audit_sweep_record(csvFile)
% Audit time between observed channel value changes in wide-format sweep.
% Rows from different channels are asynchronous; forward-filled values
% are not new measurements. This audit cannot prove sampling bandwidth.
% SPDX-License-Identifier: MIT
opts=detectImportOptions(csvFile,'Delimiter',',');
opts=setvartype(opts,'ts','string');d=readtable(csvFile,opts);
assert(all(ismember({'ts','I_sc_A','V_sc_V'},d.Properties.VariableNames)));
ts=d.ts;
% UTC strings with fractional seconds and +00:00; avoid epoch cancellation.
date=datetime(extractBetween(ts,1,10),'InputFormat','yyyy-MM-dd','TimeZone','UTC');
t=days(date-min(date))*86400+3600*str2double(extractBetween(ts,12,13))+60*str2double(extractBetween(ts,15,16))+str2double(extractBefore(extractAfter(ts,17),'+'));
[t,ix]=sort(t);d=d(ix,:);names=["I_sc_A","V_sc_V"];rows=cell(1,0);
for j=1:numel(names)
    x=d.(char(names(j)));changed=isfinite(x)&[true;x(2:end)~=x(1:end-1)];y=diff(t(changed))*1000;y=y(y>0);
    rows{j}=struct('channel',names(j),'changes',sum(changed),'median_ms',median(y),'min_ms',min(y),'fraction_le_half_ms',mean(y<=.5),'min_value',min(x,[],'omitnan'),'max_value',max(x,[],'omitnan'));
end
report=struct('raw_rows',height(d),'duration_s',t(end)-t(1),'channels',struct2table([rows{:}]),'energy_column_present',any(contains(lower(string(d.Properties.VariableNames)),"energy")));
disp(report.channels);disp(report.energy_column_present);
end
