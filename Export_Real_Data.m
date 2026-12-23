function Export_Real_Data(fileA,fileB)
% Convert the authorized raw A/B telemetry into small human-readable CSVs.
% Example: Export_Real_Data('data/experiment_A.csv','data/experiment_B.csv')
% A's additional 100 and 500 ms files support the extended sensitivity tests.
% The compact files preserve interpolation and scoring masks: they are
% processed measurements, not synthetic or newly recorded observations.
% SPDX-License-Identifier: MIT
root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'src'));
if nargin==0
    fileA=fullfile(root,'data','experiment_A.csv');
    fileB=fullfile(root,'data','experiment_B.csv');
elseif nargin~=2
    error('Supply both raw A and B paths.');
end
assert(isfile(fileA)&&isfile(fileB),'Both original long-format CSVs are required.');
shaA=sha256_file(fileA);shaB=sha256_file(fileB);
assert(strcmp(shaA,'2733248efb8ac41b1946c66e0974094d5bf53a8760ed9cf3a0eb1eb036441756'),...
    'A has a different SHA-256 fingerprint than the manuscript record.');
assert(strcmp(shaB,'ecf34a8421b43f8e4f9a91d23a53666bf820bb7e120aeebafabda322d2cf1deb'),...
    'B has a different SHA-256 fingerprint than the manuscript record.');
d=fullfile(root,'data');
for step=[.1 .2 .5]
    q=read_supercap_experiment(fileA,step);q.raw_sha256=shaA;
    assert(q.raw_rows==638525,'A does not match the documented record length.');
    write_compact_experiment(q,fullfile(d,sprintf('experiment_A_%dms.csv',round(step*1000))));
end
q=read_supercap_experiment(fileB,.2);q.raw_sha256=shaB;
assert(q.raw_rows==1411244,'B does not match the documented record length.');
write_compact_experiment(q,fullfile(d,'experiment_B_200ms.csv'));
fprintf('Compact processed A/B datasets written under %s\n',d);
end

function sha=sha256_file(path)
% The standard MATLAB JVM provides SHA-256 without an extra toolbox.
fid=fopen(path,'rb');assert(fid>0,'Cannot open source CSV.');
clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true
    chunk=fread(fid,1048576,'*uint8');
    if isempty(chunk),break,end
    md.update(typecast(chunk,'int8'));
end
digest=typecast(int8(md.digest()),'uint8');
sha=lower(reshape(dec2hex(digest,2).',1,[]));
clear clean
end
