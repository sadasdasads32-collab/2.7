function R = floquet_scan_branch(xt, sysP, Omega_fix, opts)
%FLOQUET_SCAN_BRANCH  Floquet scan along a fixed-frequency force-continued branch.
% xt: 16xM from L1, last row is Force (Fw), first 15 rows are HBM coeffs
% Omega_fix: scalar (your fixed Omega)
% R: results struct with stability flags and intervals

    if nargin < 4, opts = struct(); end
    if size(xt,1) ~= 16
        error('xt must be 16xM, got %dx%d', size(xt,1), size(xt,2));
    end

    Force = xt(end,:);
    A1    = hypot(xt(2,:), xt(3,:));

    stable = false(size(Force));
    maxrho = nan(size(Force));

    % Floquet options
    fopt.RelTol = 1e-9;
    fopt.AbsTol = 1e-11;
    fopt.solver = 'auto';
    fopt.check_path = true;

    if isfield(opts,'floquet'), fopt = merge_struct(fopt, opts.floquet); end

    for i = 1:numel(Force)
        x15 = xt(1:15,i);
        out = floquet_hbm_point(x15, sysP, Omega_fix, Force(i), fopt);
        stable(i) = out.is_stable;
        maxrho(i) = out.maxabs;
    end

    % ---- stable intervals on Force axis (multiple segments) ----
    R = struct();
    R.Force   = Force;
    R.A1      = A1;
    R.stable  = stable;
    R.maxrho  = maxrho;
    R.intervals = stable_intervals(Force, stable);

    % ---- plots (journal style) ----
    plot_journal(Force, A1, stable, Omega_fix);
    plot_diag(Force, maxrho, Omega_fix);

    % print intervals
    fprintf('Omega = %.6f\n', Omega_fix);
    if isempty(R.intervals)
        fprintf('No stable interval found (all max|rho|>=1).\n');
    else
        fprintf('Stable intervals in Fw (may be multi-interval):\n');
        for k = 1:size(R.intervals,1)
            fprintf('  [% .6f, % .6f]\n', R.intervals(k,1), R.intervals(k,2));
        end
    end
end

function s = merge_struct(a,b)
    s = a;
    fn = fieldnames(b);
    for k=1:numel(fn), s.(fn{k}) = b.(fn{k}); end
end

function ints = stable_intervals(F, st)
% Return stable intervals on the Force axis based on contiguous index blocks.
% F : vector
% st: logical vector, same length as F

    F  = F(:);
    st = st(:);

    if numel(F) ~= numel(st)
        error('stable_intervals: size mismatch.');
    end
    if all(~st)
        ints = [];
        return;
    end

    % find start/end indices of contiguous true blocks
    d = diff([false; st; false]);   % pad to detect edges
    startIdx = find(d == 1);
    endIdx   = find(d == -1) - 1;

    ints = [F(startIdx), F(endIdx)];
end


function plot_journal(F, A1, st, Omega)
    figure('Color','w'); hold on; grid on; box on;
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
    xlabel('Force amplitude $F_w$','Interpreter','latex');
    ylabel('Fundamental response $A_1$','Interpreter','latex');
    title(sprintf('Floquet stability ($\\Omega=%.3f$)', Omega), 'Interpreter','latex');

    plot(F(st),  A1(st),  'b-', 'LineWidth', 2.2);
    plot(F(~st), A1(~st), 'r--','LineWidth', 2.2);
    legend({'stable','unstable'}, 'Location','best', 'Interpreter','latex');
end

function plot_diag(F, maxrho, Omega)
    figure('Color','w'); hold on; grid on; box on;
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
    xlabel('Force amplitude $F_w$','Interpreter','latex');
    ylabel('$\max|\rho|$','Interpreter','latex');
    title('Floquet diagnostic', 'Interpreter','latex');
    plot(F, maxrho, 'k-', 'LineWidth', 1.8);
    yline(1.0,'r--','LineWidth',1.2);
    ylim([0, max(1.2, 1.05*max(maxrho(~isnan(maxrho))))]);
end
