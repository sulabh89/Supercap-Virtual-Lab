function write_compact_experiment(q,path)
% Lossless-to-double-precision representation of the synchronized series.
% CSV plus JSON metadata; retains joint observation/scoring masks.
% SPDX-License-Identifier: MIT
assert(isstruct(q)&&numel(q.t)==numel(q.mask)&&numel(q.t)>=2);
t=table(q.t,q.i,q.v,q.grid,q.cmd,q.mag,q.ref_signed,double(q.joint),double(q.mask),...
 'VariableNames',{'time_s','current_A','voltage_V','grid_power_W','reference_pu',...
 'current_magnitude_A','reference_signed_current_A','joint_observed','score_valid'});
% Explicit 17 significant digits prevent precision loss from round-tripping.
fid=fopen(path,'w');assert(fid>0,'Cannot create %s',path);
clean=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',strjoin(t.Properties.VariableNames,','));
fmt=[repmat('%.17g,',1,8),'%.17g\n'];
fprintf(fid,fmt,t{:,:}.');
clear clean
[folder,name]=fileparts(path);
meta=struct('schema_version',1,'dt_s',q.dt,'raw_rows',q.raw_rows,...
 'raw_duration_s',q.raw_duration_s,'first_bin_time_s',q.first_bin_time_s,...
 'missing_bins',q.missing_bins,'direction_ref_agreement',q.direction_ref_agreement,...
 'channel_timing',table2struct(q.channel_timing),'source','Authorized long-format laboratory telemetry after preprocessing');
if isfield(q,'raw_sha256'),meta.raw_sha256=q.raw_sha256;end
fid=fopen(fullfile(folder,[name '.json']),'w');assert(fid>0,'Cannot write metadata');
clean=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(meta));clear clean
end
