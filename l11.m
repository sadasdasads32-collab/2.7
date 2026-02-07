%% ============================================================
%  Fixed-frequency force continuation (Level-1) for a nonlinear system
%  Journal-quality script: reproducible, robust LP detection, publication plots
%  Requirements: FRF.m, L1.m, branch_follow2.m, nondim_temp2.m

%  定频扫力  
% ============================================================
clear; clc; close all;

global Fw FixedOmega
FixedOmega = [];   % keep empty for FRF stage

%% -----------------------------
% (1) Parameters (reported explicitly)
% -----------------------------
P.mu    = 0.2;
P.al1   = 0.01;
P.ga1   = 1.5;
P.ze1   = 0.005;
P.be1   = 1.0;
P.be2   = 1.0;
P.lam   = 0.5;
P.kap_e = 0.05;
P.kap_c = 1.0;
P.sigma = 1.0;

% Pack parameters (keep ONE canonical ordering)
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c]
sysP = [P.be1, P.be2, P.mu, P.al1, P.ga1, P.ze1, P.lam, P.kap_e, P.kap_c,P.sigma];

%% -----------------------------
% (2) Experiment settings (reproducibility & robustness)
% -----------------------------
cfg.Fw_FRF  = 0.5;    % forcing amplitude used in FRF sweep
cfg.F_min   = 0.00;   % start force for continuation
cfg.F_max   = 1.20;   % (soft) target range for plots (L1 may go beyond)
cfg.dF      = 0.005;  % continuation step (smaller => better capture but slower)
cfg.omega_offset = +0.40;  % choose omega at peak + offset (hardening case)
cfg.smooth_win = 21;       % smoothing window for derivative-based LP detection (odd)
cfg.LP_gap   = 25;         % minimum index gap between LPs (de-noise)

% Output
cfg.save_fig = true;
cfg.fig_dir  = 'fig_out';
cfg.fig_fmt  = '-dpdf';    % vector, journal-friendly (also can use -depsc)

if cfg.save_fig && ~exist(cfg.fig_dir,'dir')
    mkdir(cfg.fig_dir);
end

%% -----------------------------
% (3) Step 1: FRF sweep to obtain a reliable initial guess
% -----------------------------
Fw = cfg.Fw_FRF;
FixedOmega = [];   % FRF mode

x_mrc = FRF(sysP); % expected: 16xN, last row Omega

W  = x_mrc(end,:);
A1 = hypot(x_mrc(2,:), x_mrc(3,:));   % primary mass fundamental
A2 = hypot(x_mrc(7,:), x_mrc(8,:));   % secondary mass fundamental

[~, i_pk] = max(A1);
W_pk = W(i_pk);

Omega_target = W_pk + cfg.omega_offset;
[~, idx] = min(abs(W - Omega_target));

Omega_fix = W(idx);
x0_15     = x_mrc(1:15, idx);
x_start   = [x0_15; Omega_fix];   % enforce 16x1: [coeffs; Omega]

fprintf('FRF peak Omega = %.6f, choose fixed Omega = %.6f (offset %+0.3f)\n', ...
        W_pk, Omega_fix, cfg.omega_offset);

%% -----------------------------
% (4) Step 2: Level-1 continuation at fixed Omega, sweeping Force
% -----------------------------
FixedOmega = Omega_fix;   % lock for nondim_temp2 (if your model uses it)
Fw = cfg.F_min;           % starting force (L1 reads global Fw)

xt = L1(x_start, sysP, cfg.dF);  % expected: 16xM, last row Force

Force = xt(end,:);
Amp1  = hypot(xt(2,:), xt(3,:));
Amp2  = hypot(xt(7,:), xt(8,:));
TRF   = P.be2 * Amp2;

% Basic sanity checks (reviewer will ask)
if any(~isfinite(Force)) || any(~isfinite(Amp1))
    warning('Non-finite values detected in continuation results. Check solver stability.');
end

%% -----------------------------
% (5) Step 3: PERFECT LP (fold) detection + consistent mapping
% -----------------------------
s = 1:numel(Force);

% Smooth Force for stable derivative estimation
Force_s = smoothdata(Force, 'movmean', cfg.smooth_win);

% Numerical derivative w.r.t. s
dFds = gradient(Force_s, s);

% Normalize derivative (better-looking diagnostic)
dFds_n = dFds ./ max(abs(dFds) + eps);

% LP candidates: sign changes of dF/ds
sgn = sign(dFds_n);
chg = find(diff(sgn) ~= 0) + 1;

% Filter: remove near-zero noise around candidate (local peak must exceed tol)
tol = 1e-3;  % now tol is in normalized scale
keep = false(size(chg));
for k = 1:numel(chg)
    i = chg(k);
    iL = max(1, i-5); iR = min(numel(dFds_n), i+5);
    keep(k) = (max(abs(dFds_n(iL:iR))) > tol);
end
chg = chg(keep);

% Enforce minimum separation (de-noise)
LP_raw = [];
for k = 1:numel(chg)
    if isempty(LP_raw) || (chg(k) - LP_raw(end) > cfg.LP_gap)
        LP_raw(end+1) = chg(k); %#ok<AGROW>
    end
end

% Perfect selection: choose TWO most "prominent" LPs (by local curvature/|dFds| slope)
% If more than 2 are found (rare but possible), rank them.
LP = LP_raw;
if numel(LP) > 2
    score = zeros(size(LP));
    for k = 1:numel(LP)
        i = LP(k);
        iL = max(2, i-10); iR = min(numel(dFds_n)-1, i+10);
        % score uses local derivative variation (sharpness)
        score(k) = max(abs(diff(dFds_n(iL:iR))));
    end
    [~, ord] = sort(score, 'descend');
    LP = sort(LP(ord(1:2)));   % keep two, ordered along s
end

fprintf('Continuation points = %d | Force range = %.4f -> %.4f | LP detected = %d\n', ...
        numel(Force), min(Force), max(Force), numel(LP));

%% -----------------------------
% (6) PERFECT publication-quality plots (consistent LP markers everywhere)
% -----------------------------
lw_main = 2.4;
lw_aux  = 2.0;

% Convenience: LP indices and labels
has2LP = (numel(LP) >= 2);
if has2LP
    i1 = LP(1); i2 = LP(2);
end

% Caption-like parameter stamp (reproducibility)
stamp = sprintf('$\\Omega=%.3f,\\ \\mu=%.2f,\\ \\alpha_1=%.3f,\\ \\zeta=%.3f,\\ \\lambda=%.2f,\\ \\kappa_e=%.2f,\\ \\kappa_c=%.2f$', ...
                Omega_fix, P.mu, P.al1, P.ze1, P.lam, P.kap_e, P.kap_c);

% ---- Fig 1: Force–A1
fig1 = figure('Color','w'); clf; hold on; grid on; box on;
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
xlabel('Force amplitude $F$','Interpreter','latex');
ylabel('Fundamental response $A_1$','Interpreter','latex');
title(sprintf('Fixed-frequency force continuation ($\\Omega=%.3f$)', Omega_fix), 'Interpreter','latex');

if ~has2LP
    plot(Force, Amp1, 'k-', 'LineWidth', lw_main);
    leg = legend({'Solution branch'}, 'Interpreter','latex', 'Location','northwest');
else
    % Stable–unstable–stable segmentation
    p1 = plot(Force(1:i1),   Amp1(1:i1),   'b-',  'LineWidth', lw_main);
    p2 = plot(Force(i1:i2),  Amp1(i1:i2),  'r--', 'LineWidth', lw_main);
    p3 = plot(Force(i2:end), Amp1(i2:end), 'b-',  'LineWidth', lw_main);

    % LP markers
    plot(Force([i1 i2]), Amp1([i1 i2]), 'ko', 'MarkerFaceColor','k', 'LineWidth', lw_aux);

    % LP labels with offset (avoid overlap)
    dx1 = 0.02 * (max(Force)-min(Force));
    dy1 = 0.03 * (max(Amp1)-min(Amp1));
    text(Force(i1)+dx1, Amp1(i1)+dy1, 'LP1', 'Interpreter','latex', 'FontSize',12);
    text(Force(i2)+dx1, Amp1(i2)-dy1, 'LP2', 'Interpreter','latex', 'FontSize',12);

    leg = legend([p1 p2], {'Stable branch (inferred)', 'Unstable branch (inferred)'}, ...
                 'Interpreter','latex', 'Location','northwest');
end

% Parameter stamp (top-left inside axes)
xL = xlim; yL = ylim;
text(xL(1)+0.03*(xL(2)-xL(1)), yL(2)-0.06*(yL(2)-yL(1)), stamp, ...
     'Interpreter','latex', 'FontSize',10, 'BackgroundColor','w', 'EdgeColor',[0.2 0.2 0.2]);

% ---- Fig 2: TRF–Force (mark both LPs + labels)
fig2 = figure('Color','w'); clf; hold on; grid on; box on;
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
xlabel('Force amplitude $F$','Interpreter','latex');
ylabel('TRF proxy $\approx \beta_2 A_2$','Interpreter','latex');
title(sprintf('TRF proxy under force sweep ($\\Omega=%.3f$)', Omega_fix), 'Interpreter','latex');

plot(Force, TRF, 'k-', 'LineWidth', lw_main);

if has2LP
    plot(Force([i1 i2]), TRF([i1 i2]), 'ko', 'MarkerFaceColor','k', 'LineWidth', lw_aux);

    dx = 0.02 * (max(Force)-min(Force));
    dy = 0.03 * (max(TRF)-min(TRF));
    text(Force(i1)+dx, TRF(i1)+dy, 'LP1', 'Interpreter','latex', 'FontSize',12);
    text(Force(i2)+dx, TRF(i2)-dy, 'LP2', 'Interpreter','latex', 'FontSize',12);

    % Optional: vertical guide lines at LP forces (very journal-like)
    xline(Force(i1), 'k:', 'LineWidth', 1.2);
    xline(Force(i2), 'k:', 'LineWidth', 1.2);
end

% Add same parameter stamp
xL = xlim; yL = ylim;
text(xL(1)+0.03*(xL(2)-xL(1)), yL(2)-0.06*(yL(2)-yL(1)), stamp, ...
     'Interpreter','latex', 'FontSize',10, 'BackgroundColor','w', 'EdgeColor',[0.2 0.2 0.2]);

% ---- Fig 3: Fold detection diagnostic (normalized) with LP1/LP2 labels
fig3 = figure('Color','w'); clf; hold on; grid on; box on;
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
xlabel('Continuation index $s$','Interpreter','latex');
ylabel('Normalized $dF/ds$ (smoothed)','Interpreter','latex');
title('Fold detection diagnostic', 'Interpreter','latex');

plot(s, dFds_n, 'b-', 'LineWidth', lw_aux);
yline(0,'k--','LineWidth',1.2);

if ~isempty(LP)
    plot(LP, dFds_n(LP), 'ro', 'MarkerFaceColor','r', 'LineWidth', 1.2);
    if has2LP
        text(LP(1)+20, dFds_n(LP(1)), 'LP1', 'Interpreter','latex', 'FontSize',12);
        text(LP(2)+20, dFds_n(LP(2)), 'LP2', 'Interpreter','latex', 'FontSize',12);
    end
end

% Add parameter stamp in diagnostic too (optional)
xL = xlim; yL = ylim;
text(xL(1)+0.03*(xL(2)-xL(1)), yL(2)-0.06*(yL(2)-yL(1)), stamp, ...
     'Interpreter','latex', 'FontSize',10, 'BackgroundColor','w', 'EdgeColor',[0.2 0.2 0.2]);

%% -----------------------------
% (7) Export figures (vector PDF, journal-friendly)
% -----------------------------
if cfg.save_fig
    f1 = fullfile(cfg.fig_dir, sprintf('Force_A1_Omega_%0.3f', Omega_fix));
    f2 = fullfile(cfg.fig_dir, sprintf('Force_TRF_Omega_%0.3f', Omega_fix));
    f3 = fullfile(cfg.fig_dir, sprintf('FoldDiag_Omega_%0.3f', Omega_fix));

    print(fig1, f1, cfg.fig_fmt);
    print(fig2, f2, cfg.fig_fmt);
    print(fig3, f3, cfg.fig_fmt);

    fprintf('Figures saved to folder: %s\n', cfg.fig_dir);
end
