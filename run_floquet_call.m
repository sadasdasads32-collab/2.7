%% ============================================================
%  run_floquet_call.m  (NO clear/clc)
%  Requires: xt (16xM), sysP(1x9), Omega_fix (scalar)
%必须先运行l11
%% ============================================================
close all;   % 只关图，不清变量

% ---- sanity checks ----
assert(exist('xt','var')==1, 'xt not found in workspace.');
assert(exist('sysP','var')==1, 'sysP not found in workspace.');
assert(exist('Omega_fix','var')==1, 'Omega_fix not found in workspace.');

assert(size(xt,1)==16, 'xt must be 16xM. Got %dx%d.', size(xt,1), size(xt,2));
assert(numel(sysP)==10, 'sysP must be 1x10.');
assert(isscalar(Omega_fix) && isfinite(Omega_fix) && Omega_fix>0, 'Omega_fix must be positive scalar.');

% ---- PATH CHECK ----
disp('--- PATH CHECK ---');
disp(['ode45 resolved to: ', which('ode45')]);
disp(['deval resolved to: ', which('deval')]);

% ---- opts ----
opts = struct();
opts.floquet.RelTol = 1e-9;
opts.floquet.AbsTol = 1e-11;
opts.floquet.solver = 'auto';
opts.floquet.check_path = true;

% ---- run ----
R = floquet_scan_branch(xt, sysP, Omega_fix, opts);

% ---- print summary ----
fprintf('\n==== SUMMARY ====\n');
fprintf('Omega_fix = %.6f\n', Omega_fix);
fprintf('Points    = %d\n', numel(R.Force));
fprintf('Force range: [%.6f, %.6f]\n', min(R.Force), max(R.Force));
fprintf('Stable points: %d (%.1f%%)\n', nnz(R.stable), 100*nnz(R.stable)/numel(R.stable));

if isempty(R.intervals)
    fprintf('Stable intervals: NONE\n');
else
    fprintf('Stable intervals in Fw:\n');
    for k = 1:size(R.intervals,1)
        fprintf('  [% .6f, % .6f]\n', R.intervals(k,1), R.intervals(k,2));
    end
end
