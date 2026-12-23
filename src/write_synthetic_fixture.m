function write_synthetic_fixture(path)
% Generate public SYNTHETIC long-format telemetry. The grid-labelled channel
% carries simulated DC power solely to exercise the importer schema.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1,path=fullfile(root,'data','synthetic_telemetry_demo.csv');end
p=[17.6 .031 .0197 (.0197*.141) .905 (.905*266.6) 5.78e-4 (5.78e-4*99996)];
t=(0:600)'*.2;levels=[0 30 -20 0 45 -35 15 0];I=levels(min(floor(t/15)+1,8)).';I=I(:);
s=ground_truth_3RC_voltage(I,.2,p,320,'capacitor');
prefix='telemark_hybrid/usn_supercap/';fid=fopen(path,'w');assert(fid>0);
clean=onCleanup(@()fclose(fid));fprintf(fid,'ts,topic,value\n');
day=datetime(2026,1,1,0,0,0,'TimeZone','UTC');
for k=1:numel(t)
    write(t(k),'chess/out/y/i_dir',double(I(k)>=0));
    write(t(k)+.001,'chess/out/P/ref_pu',.5*sign(I(k)));
    write(t(k)+.002,'plc/out/I/sc_a',abs(I(k)));
    write(t(k)+.003,'plc/out/V/sc_v',s.v(k));
    write(t(k)+.004,'meter/out/P/grid_w',s.power(k));
end
write(t(end)+.2,'meter/out/P/grid_w',0);
    function write(sec,topic,val)
        tt=day+seconds(sec);tt.Format='yyyy-MM-dd HH:mm:ss.SSSSSS';
        fprintf(fid,'%s+00:00,%s%s,%.17g\n',char(tt),prefix,topic,val);
    end
end
