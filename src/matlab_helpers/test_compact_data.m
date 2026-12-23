function test_compact_data
% Round-trip actual format, with a synthetic fixture. No hardware claim.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
src=fullfile(root,'data','synthetic_telemetry_demo.csv');
q=read_supercap_experiment(src,.2);tmp=tempname;mkdir(tmp);
clean=onCleanup(@()rmdir(tmp,'s')); %#ok<NASGU>
file=fullfile(tmp,'test_200ms.csv');
write_compact_experiment(q,file);r=read_supercap_experiment(file,.2);
for name={'t','i','v','grid','cmd','mag','ref_signed'}
    n=name{1};assert(max(abs(r.(n)-q.(n)))<1e-10,'Round-trip mismatch in %s',n);
end
assert(isequal(q.mask,r.mask)&&isequal(q.joint,r.joint)&&q.raw_rows==r.raw_rows);
assert(isequal(q.missing_bins,r.missing_bins));
fprintf('Compact CSV and metadata round-trip fixture passed.\n');
end
