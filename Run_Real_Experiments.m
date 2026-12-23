function report=Run_Real_Experiments()
% Run both measured records with no synthetic fallback.
% The final receipt is written only after trace and score checks pass.
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'),fullfile(root,'src','matlab_helpers'),'-begin');
out=fullfile(root,'generated','physical');
if ~isfolder(out), mkdir(out); end
receipt=fullfile(out,'REAL_DATA_USED.txt');
if isfile(receipt), delete(receipt); end
logfile=fullfile(out,'run_log.txt');
fid=fopen(logfile,'w');
assert(fid>=0,'Cannot write the log. Extract the project to a writable folder.');
fclose(fid);
diary(logfile);
stopLog=onCleanup(@() diary('off')); %#ok<NASGU>
try
    fprintf('Supercap Virtual Lab 1.4.3 | %s | %s | %s\n',version,computer,datestr(now,31));
    fprintf('Project folder: %s\n',root);
    fileA=fullfile(root,'data','experiment_A_200ms.csv');
    fileB=fullfile(root,'data','experiment_B_200ms.csv');
    assert(isfile(fileA)&&isfile(fileB), ...
        'Missing real data. Restore the CSV and JSON pairs under data/. No synthetic substitution.');
    fprintf('1/3 Checking processed laboratory measurements...\n');
    a=read_compact_experiment(fileA,.2);
    b=read_compact_experiment(fileB,.2);
    check_record(a,638525,2723,2701,'2733248efb8ac41b1946c66e0974094d5bf53a8760ed9cf3a0eb1eb036441756');
    check_record(b,1411244,6101,6071,'ecf34a8421b43f8e4f9a91d23a53666bf820bb7e120aeebafabda322d2cf1deb');
    fprintf('A: %s | %d valid observations\n',fileA,nnz(a.mask));
    fprintf('B: %s | %d valid observations\n',fileB,nnz(b.mask));
    fprintf('2/3 Fitting A and replaying A and B. Nonlinear fitting can take several minutes.\n');
    report=Paper_Validation(fileA,fileB,out);
    fprintf('3/3 Verifying measured inputs and recalculating errors from output traces...\n');
    am=a.mask & ((1:numel(a.t))' > floor(.6*(numel(a.t)-1))+1);
    verify_trace(a,report.A_3RC,am,report.comparison.A_open_loop_RMSE_V(4), ...
        report.comparison.A_KF_prior_RMSE_V(4),report.comparison.A_corrected_V(4));
    verify_trace(b,report.B_3RC,b.mask,report.comparison.B_open_loop_RMSE_V(4), ...
        report.comparison.B_KF_prior_RMSE_V(4),report.comparison.B_corrected_V(4));
    disp(report.comparison);
    msg=sprintf(['REAL DATA USED: A and B\nRun: %s\nMATLAB: %s\n' ...
        'A: %s\nB: %s\nA fit: %d | A held out: %d | B test: %d\n' ...
        'Raw source SHA-256 identifiers from metadata:\nA: %s\nB: %s\n' ...
        '3-RC corrected open-loop RMSE (V) A %.5f B %.5f\n' ...
        '3-RC KF prior RMSE (V) A %.5f B %.5f\n' ...
        'Verified input time, reconstructed current, terminal voltage, scoring masks and RMSE.\n'], ...
        datestr(now,31),version,fileA,fileB,nnz(a.mask)-nnz(am),nnz(am),nnz(b.mask), ...
        a.raw_sha256,b.raw_sha256,report.comparison.A_corrected_V(4),report.comparison.B_corrected_V(4), ...
        report.comparison.A_KF_prior_RMSE_V(4),report.comparison.B_KF_prior_RMSE_V(4));
    fid=fopen(receipt,'w');assert(fid>=0,'Could not write the run receipt.');
    fprintf(fid,'%s',msg);fclose(fid);
    fprintf('%sResults: %s\n',msg,out);
catch problem
    fprintf(2,'Laboratory run stopped.\n%s\n',getReport(problem,'extended','hyperlinks','off'));
    rethrow(problem);
end
end

function check_record(r,nraw,nbins,nvalid,sha)
assert(isfield(r,'raw_sha256') && strcmpi(char(r.raw_sha256),sha), ...
    'Source identifier missing or mismatched. Use the original compact JSON and CSV pair.');
assert(r.raw_rows==nraw && numel(r.t)==nbins && nnz(r.mask)==nvalid, ...
    'Unexpected measurement count. Check the data pack.');
assert(any(r.i(r.mask)>0) && any(r.i(r.mask)<0) && max(r.v)>min(r.v), ...
    'Expected changing voltage and current in both directions.');
end

function verify_trace(r,z,m,ol,kf,corrected)
assert(isequal(z.time_s,r.t) && isequal(z.reconstructed_current_A,r.i) && ...
    isequal(z.measured_voltage_V,r.v) && isequal(z.scored,m) && isequal(z.observed,r.joint), ...
    'Output trace does not match input observations.');
y=[z.open_loop_V z.KF_prior_V z.corrected_open_loop_V];
scores=sqrt(mean((y(m,:)-r.v(m)).^2,1));
assert(all(abs(scores-[ol kf corrected])<1e-8),'Recalculated scores disagree with results.');
end
