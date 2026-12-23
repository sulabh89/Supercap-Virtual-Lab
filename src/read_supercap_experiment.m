function r=read_supercap_experiment(path,dt)
% Reconstruct signed DC current and synchronize asynchronous UTC telemetry.
% CSV columns ts,topic,value. Recorded direction 0=charge,1=discharge.
% No clipping, reset, or real-data parameter fitting. SPDX-License-Identifier: MIT
if nargin<2,dt=.2;end
addpath(fullfile(fileparts(mfilename("fullpath")),"matlab_helpers"));
assert(isscalar(dt)&&isfinite(dt)&&dt>0);
fid=fopen(path,'rt');assert(fid>=0,'Unable to open input CSV.');
header=fgetl(fid);fclose(fid);
if startsWith(header,'time_s,')
    r=read_compact_experiment(path,dt);return
end
opts=detectImportOptions(path,'Delimiter',',');
assert(all(ismember({'ts','topic','value'},opts.VariableNames)),...
    'Expected long-format ts,topic,value telemetry CSV');
opts=setvartype(opts,{'ts','topic'},'string');
opts=setvartype(opts,'value','double');
q=readtable(path,opts);
% Logger stores UTC offsets +00:00. Work in seconds relative to first calendar day
% to avoid cancellation from Unix epoch values when applying the bin boundaries.
ts=q.ts;assert(all(endsWith(ts,'+00:00')),'Expected UTC (+00:00) timestamp strings');
[daysList,~,dayIndex]=unique(extractBetween(ts,1,10));
dates=datetime(daysList,'InputFormat','yyyy-MM-dd','TimeZone','UTC');
dayOffset=days(dates-min(dates));
hh=str2double(extractBetween(ts,12,13));mm=str2double(extractBetween(ts,15,16));
ss=str2double(extractBefore(extractAfter(ts,17),'+'));
time=dayOffset(dayIndex)*86400+hh*3600+mm*60+ss;
assert(all(isfinite(time))&&all(isfinite(q.value)),'Non-finite raw timestamp/value');
time=time-min(time);duration=max(time);nb=floor(duration/dt);
assert(nb>=2,'Record too short');
topic=erase(q.topic,'telemark_hybrid/usn_supercap/');
[ti,mag]=channel('plc/out/I/sc_a');
[td,dir]=channel('chess/out/y/i_dir');
[tr,ref]=channel('chess/out/P/ref_pu');
[tv,v]=channel('plc/out/V/sc_v');
[tg,g]=channel('meter/out/P/grid_w');
% Logger timestamp spacing, not an independent measurement of sensor bandwidth.
timing=struct2table([spacing(ti,'current magnitude'),spacing(tv,'terminal voltage'),spacing(td,'direction flag')]);
assert(all(ismember(dir,[0,1]))&&all(mag>=0),'Unexpected direction/current units');
% Keep last sample for repeated state timestamps; causal predecessor lookup.
[td,ix]=unique(td,'last');dir=dir(ix);
[tr,ix]=unique(tr,'last');ref=ref(ix);
di=discretize(ti,[td;Inf]);ri=discretize(ti,[tr;Inf]);
keep=~isnan(di)&~isnan(ri);
ti=ti(keep);mag=mag(keep);direction=dir(di(keep));rc=ref(ri(keep));
signed=(2*direction-1).*mag;refSigned=sign(rc).*mag;
active=rc~=0;agreement=mean((2*direction(active)-1)==sign(rc(active)));
magBin=binmedian(ti,mag);iBin=binmedian(ti,signed);rsBin=binmedian(ti,refSigned);
vBin=binmedian(tv,v);gBin=binmedian(tg,g);
% Controller command is last recorded value per bin, held forward.
b=binindex(tr);valid=b>=1&b<=nb;bb=b(valid);rr=ref(valid);
[ub,last]=unique(bb,'last');cmd=NaN(nb,1);cmd(ub)=rr(last);
cmd=fillmissing(cmd,'previous');
a=[magBin,iBin,rsBin,vBin,gBin,cmd];
joint=all(isfinite(a(:,[2 4 5 6])),2);ix=find(joint);
assert(numel(ix)>=2,'Insufficient synchronized samples');
j0=ix(1);j1=ix(end);a=a(j0:j1,:);joint=joint(j0:j1);
missing=sum(isnan(a),1);a=fillmissing(a,'linear',1);
assert(all(isfinite(a(:))),'Unfilled synchronized record');
mask=joint;mask(1)=false;t=(0:size(a,1)-1)'*dt;
r=struct('t',t,'dt',dt,'i',a(:,2),'v',a(:,4),'grid',a(:,5),'cmd',a(:,6),...
 'mag',a(:,1),'ref_signed',a(:,3),'mask',mask,'joint',joint,'raw_rows',height(q),...
 'raw_duration_s',duration,'first_bin_time_s',(j0-.5)*dt,'missing_bins',missing,...
 'direction_ref_agreement',agreement,'filename',string(path),'channel_timing',timing);
    function z=spacing(tt,name)
        d=diff(tt);d=d(d>0);
        if isempty(d),med=NaN;p95=NaN;fast=NaN;else,med=median(d)*1000;p95=linear_quantile(d,.95)*1000;fast=mean(d<=.0027777);end
        z=struct('channel',string(name),'records',numel(tt),'median_spacing_ms',med,'p95_spacing_ms',p95,'fraction_spacing_le_nominal_fast_tau',fast);
    end
    function [tt,xx]=channel(key)
        sel=topic==key;assert(any(sel),'Required telemetry channel missing: %s',key);
        tt=time(sel);xx=q.value(sel);[tt,idx]=sort(tt,'ascend');xx=xx(idx);
    end
    function b=binindex(tt)
        b=floor(tt/dt+1e-8)+1;
    end
    function y=binmedian(tt,xx)
        b=binindex(tt);ok=b>=1&b<=nb;
        y=accumarray(b(ok),xx(ok),[nb 1],@median,NaN);
    end
end
