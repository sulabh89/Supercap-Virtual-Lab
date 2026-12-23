function test_preprocessing
% Small synthetic asynchronous CSV fixture: last direction/reference, bin medians,
% retained current at zero reference, first pair excluded.
root=fileparts(fileparts(mfilename('fullpath')));addpath(root);
path=[tempname '.csv'];cleanup=onCleanup(@()delete(path));fid=fopen(path,'w'); %#ok<NASGU>
assert(fid>0);fprintf(fid,'ts,topic,value\n');prefix='telemark_hybrid/usn_supercap/';
write(.00,'chess/out/y/i_dir',0);write(.00,'chess/out/P/ref_pu',-0.5);
write(.04,'plc/out/I/sc_a',10);write(.08,'plc/out/V/sc_v',300);write(.09,'meter/out/P/grid_w',-3000);
write(.20,'chess/out/P/ref_pu',0);
write(.23,'plc/out/I/sc_a',6);write(.27,'plc/out/V/sc_v',301);write(.28,'meter/out/P/grid_w',0);
write(.40,'chess/out/y/i_dir',1);write(.40,'chess/out/P/ref_pu',0.5);
write(.43,'plc/out/I/sc_a',7);write(.47,'plc/out/V/sc_v',299);write(.48,'meter/out/P/grid_w',2000);
write(.65,'plc/out/V/sc_v',298);
fclose(fid);
r=read_supercap_experiment(path,.2);
assert(max(abs(r.t-[0;.2;.4]))<1e-12);assert(isequal(r.i,[-10;-6;7]));
assert(isequal(r.ref_signed,[-10;0;7]));assert(isequal(r.mask,[false;true;true]));
assert(r.direction_ref_agreement==1);disp('MATLAB preprocessing fixture passed.');
    function write(t,topic,value)
        fprintf(fid,'2026-09-25 00:00:%09.6f+00:00,%s%s,%.15g\n',t,prefix,topic,value);
    end
end
