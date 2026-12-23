function r=read_compact_experiment(path,dt)
% Load compact preprocessed data exported from raw telemetry. Do not rebin
% already-binned observations. Adjacent rate-specific files are used if needed.
% SPDX-License-Identifier: MIT
path=char(path);[folder,name]=fileparts(path);
token=regexp(name,'^(.*)_([0-9]+)ms$','tokens','once');
assert(~isempty(token),'Compact file must use the documented NAME_RATEms.csv format.');
if str2double(token{2})~=round(dt*1000)
    path=fullfile(folder,sprintf('%s_%dms.csv',token{1},round(dt*1000)));
    assert(isfile(path),'Required rate-specific data absent: %s. Run Export_Real_Data.',path);
end
[folder,name]=fileparts(path);mpath=fullfile(folder,[name '.json']);
assert(isfile(mpath),'Missing compact data metadata: %s',mpath);
meta=jsondecode(fileread(mpath));
assert(meta.schema_version==1&&abs(meta.dt_s-dt)<1e-12,'Incorrect compact data schema or time step.');
fid=fopen(path,'rt');assert(fid>=0,'Cannot open compact data file.');
header=strtrim(fgetl(fid));fclose(fid);
cols={'time_s','current_A','voltage_V','grid_power_W','reference_pu',...
 'current_magnitude_A','reference_signed_current_A','joint_observed','score_valid'};
assert(strcmp(header,strjoin(cols,',')),'Unexpected compact CSV header or column order.');
x=readmatrix(path,'Delimiter',',','NumHeaderLines',1);
assert(size(x,2)==numel(cols),'Incorrect column count.');
assert(size(x,1)>=2&&all(isfinite(x(:)))&&abs(x(1,1))<1e-12&&...
 max(abs(diff(x(:,1))-dt))<1e-8,'Invalid compact time series.');
assert(all(ismember(x(:,8),[0,1]))&&all(ismember(x(:,9),[0,1]))&&...
 x(1,8)==1&&x(end,8)==1&&x(1,9)==0&&isequal(x(2:end,8),x(2:end,9)),...
 'Invalid joint observation or scoring mask.');
timing=struct2table(meta.channel_timing);timing.channel=string(timing.channel);
r=struct('t',x(:,1),'dt',dt,'i',x(:,2),'v',x(:,3),'grid',x(:,4),'cmd',x(:,5),...
 'mag',x(:,6),'ref_signed',x(:,7),'mask',logical(x(:,9)),'joint',logical(x(:,8)),...
 'raw_rows',meta.raw_rows,'raw_duration_s',meta.raw_duration_s,...
 'first_bin_time_s',meta.first_bin_time_s,'missing_bins',meta.missing_bins(:).',...
 'direction_ref_agreement',meta.direction_ref_agreement,'filename',string(path),'channel_timing',timing);
if isfield(meta,'raw_sha256'),r.raw_sha256=meta.raw_sha256;end
end
