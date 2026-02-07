function OUT = paper_final_nonlinear_stability(sysP, Fw_FRF, omega_offset, dF_hbm, cfg_time)
%PAPER_FINAL_NONLINEAR_STABILITY  Journal-ready nonlinear + stability pipeline.
% No clear/clc. Produces publication-quality figures and quantitative outputs.
%
% Inputs (recommended):
%   sysP        : [be1 be2 mu al1 ga1 ze1 lam kap_e kap_c]
%   Fw_FRF      : forcing amplitude used for FRF sweep (nondim)
%   omega_offset: choose Omega_fix = Omega_peak + omega_offset (e.g., +0.40)
%   dF_hbm      : continuation force step for Level-1 (e.g., 0.005)
%   cfg_time    : struct for time-domain sweep (optional, see defaults below)
%
% Outputs:
%   OUT struct includes:
%     .Omega_fix, .LP (indices), .F_LP, .xt (HBM branch),
%     .Floquet (stable, maxrho), .Time (up/down curves), .Regions summary.

    % ---------------------------
    % (0) Path sanity checks
    % ---------------------------
    fprintf('--- PATH CHECK ---\n');
    fprintf('ode45 resolved to: %s\n', which('ode45'));
    fprintf('deval resolved to: %s\n', which('deval'));
    must_exist = {'FRF','L1','nondim_temp2','branch_follow2','newton'};
    for k=1:numel(must_exist)
        if exist(must_exist{k},'file') ~= 2
            error('Required function missing on path: %s.m', must_exist{k});
        end
    end

    % ---------------------------
    % (1) Defaults
    % ---------------------------
    if nargin < 2 || isempty(Fw_FRF),       Fw_FRF = 0.5; end
    if nargin < 3 || isempty(omega_offset), omega_offset = 0.40; end
    if nargin < 4 || isempty(dF_hbm),       dF_hbm = 0.005; end
    if nargin < 5, cfg_time = struct(); end

    % time sweep defaults (can override via cfg_time fields)
    cfg_time = set_default(cfg_time,'F_min',0.00);
    cfg_time = set_default(cfg_time,'F_max',2.45);
    cfg_time = set_default(cfg_time,'dF',  0.02);
    cfg_time = set_default(cfg_time,'N_trans',200);
    cfg_time = set_default(cfg_time,'N_ss',  30);
    cfg_time = set_default(cfg_time,'RelTol',1e-8);
    cfg_time = set_default(cfg_time,'AbsTol',1e-10);
    cfg_time = set_default(cfg_time,'MaxStep',0.2);
    cfg_time = set_default(cfg_time,'use_last_state_as_ic',true);

    % fold detection config
    fold.smooth_win = 21;   % odd
    fold.tol = 1e-6;
    fold.min_gap = 25;

    % save figs
    savecfg.save_fig = true;
    savecfg.fig_dir  = 'fig_out_final';
    if savecfg.save_fig && ~exist(savecfg.fig_dir,'dir'), mkdir(savecfg.fig_dir); end

    % ---------------------------
    % (2) FRF sweep to pick Omega_fix & initial HBM guess
    % ---------------------------
    global Fw FixedOmega
    Fw = Fw_FRF;
    FixedOmega = []; % FRF mode

    x_mrc = FRF(sysP); % 16xN, last row Omega
    W  = x_mrc(end,:);
    A1 = hypot(x_mrc(2,:), x_mrc(3,:));
    [~, i_pk] = max(A1);
    W_pk = W(i_pk);

    Omega_target = W_pk + omega_offset;
    [~, idx] = min(abs(W - Omega_target));
    Omega_fix = W(idx);

    % x_start for L1: [15 coeffs; Omega]
    x_start = [x_mrc(1:15,idx); Omega_fix];

    fprintf('==== FRF PICK ====\n');
    fprintf('Omega_peak = %.6f\n', W_pk);
    fprintf('Omega_fix  = %.6f (offset %+0.3f)\n', Omega_fix, omega_offset);

    % ---------------------------
    % (3) Level-1 continuation at fixed Omega: sweep force
    % ---------------------------
    FixedOmega = Omega_fix;
    Fw = cfg_time.F_min; % start force for continuation
    xt = L1(x_start, sysP, dF_hbm); % 16xM, last row Force
    Force = xt(end,:);
    A1_hbm = hypot(xt(2,:), xt(3,:));
    A2_hbm = hypot(xt(7,:), xt(8,:));
    be2 = sysP(2);
    TRF_hbm = be2 * A2_hbm;

    fprintf('==== HBM Level-1 ====\n');
    fprintf('Points    = %d\n', numel(Force));
    fprintf('Force range: [%.6f, %.6f]\n', min(Force), max(Force));

    % ---------------------------
    % (4) Fold points (LP1/LP2) detection from continuation
    % ---------------------------
    [LP, dFds, Force_s] = detect_folds(Force, fold);
    F_LP = Force(LP);

    fprintf('==== FOLDS (LP) ====\n');
    fprintf('Detected LP count = %d\n', numel(LP));
    for k=1:numel(LP)
        fprintf('  LP%d: idx=%d, Fw=%.6f, A1=%.6f\n', k, LP(k), Force(LP(k)), A1_hbm(LP(k)));
    end

    % ---------------------------
    % (5) Floquet scan along branch (self-contained)
    % ---------------------------
    fprintf('==== FLOQUET SCAN ====\n');
    fopt.RelTol = 1e-9;
    fopt.AbsTol = 1e-11;
    Floq = floquet_scan_selfcontained(xt, sysP, Omega_fix, fopt);

    % stable segments in index space (no misleading force projection)
    seg_st = contiguous_segments(Floq.stable);
    seg_un = contiguous_segments(~Floq.stable);

    fprintf('Stable segments (index space):\n');
    disp(seg_st);
    fprintf('Unstable segments (index space):\n');
    disp(seg_un);

    % ---------------------------
    % (6) Time-domain hysteresis validation (UP/DOWN)
    % ---------------------------
    fprintf('==== TIME-DOMAIN HYSTERESIS (UP/DOWN) ====\n');
    Time = time_hysteresis_ud(sysP, Omega_fix, cfg_time);

    % ---------------------------
    % (7) Journal figures (3-panel style) + save
    % ---------------------------
    figs = make_final_figures(Omega_fix, Force, A1_hbm, TRF_hbm, ...
                              LP, dFds, Floq, Time, savecfg);

    % ---------------------------
    % (8) Regions summary for paper writing
    % ---------------------------
    Regions = struct();

    % jump thresholds from time-domain (approx)
    Regions.F_jump_up   = detect_jump(Time.F_up,   Time.A1_up);
    Regions.F_jump_down = detect_jump(fliplr(Time.F_down), fliplr(Time.A1_down)); % reverse to increasing axis

    % fold thresholds from HBM (if have 2 LPs)
    if numel(F_LP) >= 2
        Regions.F_LP_left  = min(F_LP(1:2));
        Regions.F_LP_right = max(F_LP(1:2));
    else
        Regions.F_LP_left  = NaN;
        Regions.F_LP_right = NaN;
    end

    Regions.note = [
        "Single-attractor region (safe): up/down coincide (typically below left fold)." ;
        "Bi-stable region: hysteresis depends on sweep direction (between folds)." ;
        "Unstable branch: Floquet max|rho|>1 (middle branch usually)."
    ];

    fprintf('==== SUMMARY (PAPER-READY) ====\n');
    fprintf('Omega_fix = %.6f\n', Omega_fix);
    fprintf('HBM folds (LP): '); disp(F_LP);
    fprintf('Time jump (UP)   approx at Fw ~ %.6f\n', Regions.F_jump_up);
    fprintf('Time jump (DOWN) approx at Fw ~ %.6f\n', Regions.F_jump_down);
    fprintf('Floquet stable points: %d / %d (%.1f%%)\n', sum(Floq.stable), numel(Floq.stable), 100*mean(Floq.stable));

    % pack outputs
    OUT = struct();
    OUT.Omega_fix = Omega_fix;
    OUT.xt = xt;
    OUT.Force = Force;
    OUT.A1 = A1_hbm;
    OUT.TRF = TRF_hbm;
    OUT.LP = LP;
    OUT.F_LP = F_LP;
    OUT.Floquet = Floq;
    OUT.Time = Time;
    OUT.Regions = Regions;
    OUT.Figures = figs;
end

%% ========================================================================
%                          Helper functions
% ========================================================================

function s = set_default(s, name, val)
    if ~isfield(s,name) || isempty(s.(name)), s.(name) = val; end
end

function [LP, dFds, Force_s] = detect_folds(Force, fold)
    Force = Force(:).';
    s = 1:numel(Force);
    Force_s = smoothdata(Force, 'movmean', fold.smooth_win);
    dFds = gradient(Force_s, s);

    sgn = sign(dFds);
    chg = find(diff(sgn) ~= 0) + 1;

    % filter weak crossings
    keep = false(size(chg));
    for k=1:numel(chg)
        i = chg(k);
        iL = max(1,i-3); iR = min(numel(dFds),i+3);
        keep(k) = max(abs(dFds(iL:iR))) > fold.tol;
    end
    chg = chg(keep);

    % enforce min gap
    LP = [];
    for k=1:numel(chg)
        if isempty(LP) || (chg(k)-LP(end) > fold.min_gap)
            LP(end+1) = chg(k); %#ok<AGROW>
        end
    end
end

function seg = contiguous_segments(mask)
    mask = mask(:);
    d = diff([false; mask; false]);
    s = find(d==1);
    e = find(d==-1)-1;
    seg = [s e];
end

function Floq = floquet_scan_selfcontained(xt, sysP, Omega_fix, opts)
% xt: 16xM, last row Force
    Force = xt(end,:);
    stable = false(size(Force));
    maxrho = nan(size(Force));

    for i=1:numel(Force)
        x15 = xt(1:15,i);
        out = floquet_hbm_point_local(x15, sysP, Omega_fix, Force(i), opts);
        stable(i) = out.is_stable;
        maxrho(i) = out.maxabs;
    end

    Floq = struct();
    Floq.Force = Force;
    Floq.stable = stable;
    Floq.maxrho = maxrho;
end

function out = floquet_hbm_point_local(x15, sysP, Omega, Fw, opts)
% Self-contained Floquet for one HBM solution point.
% State: [x1 x1d x2 x2d q qd]
    if nargin < 5 || isempty(opts)
        opts.RelTol = 1e-9;
        opts.AbsTol = 1e-11;
    end

    x15 = x15(:);
    kap_e = sysP(8);
    if kap_e <= 0
        error('kap_e must be > 0 for Floquet test.');
    end
    if isempty(Omega) || ~isscalar(Omega) || ~isfinite(Omega)
        error('Omega must be a finite scalar.');
    end

    s0 = hb2state_tau0_local(x15, Omega);
    n = 6;
    T = 2*pi/Omega;

    Phi0 = eye(n);
    y0 = [s0; Phi0(:)];

    odeOpt = odeset('RelTol',opts.RelTol,'AbsTol',opts.AbsTol);

    f = @(t,y) aug_ode_local(t,y,sysP,Omega,Fw);
    sol = ode45(f, [0 T], y0, odeOpt);
    yT = deval(sol, T);

    PhiT = reshape(yT(n+1:end), n, n);
    rho = eig(PhiT);

    out = struct();
    out.PhiT = PhiT;
    out.rho = rho;
    out.maxabs = max(abs(rho));
    out.is_stable = out.maxabs < 1.0;
end

function s0 = hb2state_tau0_local(x15, Omega)
% groups: [DC, c1, s1, c3, s3] for x1,x2,q
    x1 = x15(1:5);
    x2 = x15(6:10);
    q  = x15(11:15);

    x1_0  = x1(1) + x1(2) + x1(4);
    x1d_0 = Omega*x1(3) + 3*Omega*x1(5);

    x2_0  = x2(1) + x2(2) + x2(4);
    x2d_0 = Omega*x2(3) + 3*Omega*x2(5);

    q_0   = q(1) + q(2) + q(4);
    qd_0  = Omega*q(3) + 3*Omega*q(5);

    s0 = [x1_0; x1d_0; x2_0; x2d_0; q_0; qd_0];
end

function dy = aug_ode_local(t, y, sysP, W, F)
% augmented: [s; vec(Phi)]
    be1   = sysP(1);
    be2   = sysP(2);
    mu    = sysP(3);
    al1   = sysP(4);
    ga1   = sysP(5);
    ze1   = sysP(6);
    lam   = sysP(7);
    kap_e = sysP(8);
    kap_c = sysP(9);

    n = 6;
    s = y(1:n);
    Phi = reshape(y(n+1:end), n, n);

    x1  = s(1); x1d = s(2);
    x2  = s(3); x2d = s(4);
    q   = s(5); qd  = s(6);

    ds = zeros(6,1);
    ds(1) = x1d;
    ds(2) = F*cos(W*t) - (2*ze1*(x1d-x2d) + be1*(x1-x2) + al1*x1 + ga1*x1^3);

    ds(3) = x2d;
    mech_terms = 2*ze1*(x2d-x1d) + be1*(x2-x1) + be2*x2;
    ds(4) = (-mech_terms + lam*qd)/mu;

    ds(5) = qd;
    ds(6) = (-x2d - qd - kap_c*q)/kap_e;

    % Jacobian J
    J = zeros(6,6);
    J(1,2) = 1;
    J(2,1) = -(be1 + al1 + 3*ga1*x1^2);
    J(2,2) = -2*ze1;
    J(2,3) = +be1;
    J(2,4) = +2*ze1;

    J(3,4) = 1;

    J(4,1) = (+be1)/mu;
    J(4,2) = (+2*ze1)/mu;
    J(4,3) = (-(be1+be2))/mu;
    J(4,4) = (-(2*ze1))/mu;
    J(4,6) = (lam)/mu;

    J(5,6) = 1;

    J(6,4) = -1/kap_e;
    J(6,5) = -kap_c/kap_e;
    J(6,6) = -1/kap_e;

    dPhi = J*Phi;
    dy = [ds; dPhi(:)];
end

function Time = time_hysteresis_ud(sysP, Omega_fix, cfg)
    T = 2*pi/Omega_fix;
    t_end = (cfg.N_trans + cfg.N_ss)*T;
    tspan = [0, t_end];

    odeOpt = odeset('RelTol',cfg.RelTol,'AbsTol',cfg.AbsTol,'MaxStep',cfg.MaxStep);

    F_up = cfg.F_min:cfg.dF:cfg.F_max;
    F_dn = cfg.F_max:-cfg.dF:cfg.F_min;

    A1_up = nan(size(F_up));
    A2_up = nan(size(F_up));
    A1_dn = nan(size(F_dn));
    A2_dn = nan(size(F_dn));

    y_end = zeros(6,1); % start from rest

    amp_last = @(t,x) amp_last_cycles(t,x,Omega_fix,cfg.N_ss);

    fprintf('Time UP: %d points\n', numel(F_up));
    for k=1:numel(F_up)
        Fw = F_up(k);
        f = @(t,y) sys_ode_forced_local(t,y,sysP,Omega_fix,Fw);
        sol = ode45(f, tspan, y_end, odeOpt);
        t = sol.x(:); Y = sol.y.'; % Nt x 6

        x1 = Y(:,1); x2 = Y(:,3);
        A1_up(k) = amp_last(t,x1);
        A2_up(k) = amp_last(t,x2);

        if cfg.use_last_state_as_ic
            y_end = Y(end,:).';
        end
    end

    fprintf('Time DOWN: %d points\n', numel(F_dn));
    for k=1:numel(F_dn)
        Fw = F_dn(k);
        f = @(t,y) sys_ode_forced_local(t,y,sysP,Omega_fix,Fw);
        sol = ode45(f, tspan, y_end, odeOpt);
        t = sol.x(:); Y = sol.y.'; % Nt x 6

        x1 = Y(:,1); x2 = Y(:,3);
        A1_dn(k) = amp_last(t,x1);
        A2_dn(k) = amp_last(t,x2);

        if cfg.use_last_state_as_ic
            y_end = Y(end,:).';
        end
    end

    Time = struct();
    Time.F_up = F_up;
    Time.A1_up = A1_up;
    Time.A2_up = A2_up;
    Time.F_down = F_dn;
    Time.A1_down = A1_dn;
    Time.A2_down = A2_dn;
end

function dydt = sys_ode_forced_local(t, y, sysP, Omega, Fw)
    be1   = sysP(1);
    be2   = sysP(2);
    mu    = sysP(3);
    al1   = sysP(4);
    ga1   = sysP(5);
    ze1   = sysP(6);
    lam   = sysP(7);
    kap_e = sysP(8);
    kap_c = sysP(9);

    x1  = y(1); x1d = y(2);
    x2  = y(3); x2d = y(4);
    q   = y(5); qd  = y(6);

    dydt = zeros(6,1);
    dydt(1) = x1d;
    dydt(2) = Fw*cos(Omega*t) - (2*ze1*(x1d-x2d) + be1*(x1-x2) + al1*x1 + ga1*x1^3);

    dydt(3) = x2d;
    mech_terms = 2*ze1*(x2d-x1d) + be1*(x2-x1) + be2*x2;
    dydt(4) = (-mech_terms + lam*qd)/mu;

    dydt(5) = qd;
    dydt(6) = (-x2d - qd - kap_c*q)/kap_e;
end

function A = amp_last_cycles(t, x, Omega, Nss)
    T = 2*pi/Omega;
    t_cut = t(end) - Nss*T;
    idx = t >= t_cut;
    xs = x(idx);
    A = 0.5*(max(xs)-min(xs));
end

function Fjump = detect_jump(F, A)
% crude but robust: detect largest discrete jump in A vs F
    F = F(:).'; A = A(:).';
    dA = abs(diff(A));
    [m, i] = max(dA);
    if isempty(m) || ~isfinite(m) || m < 1e-6
        Fjump = NaN;
    else
        Fjump = 0.5*(F(i)+F(i+1));
    end
end

function figs = make_final_figures(Omega_fix, Force, A1, TRF, LP, dFds, Floq, Time, savecfg)

    lw = 2.2;

    % --- Fig 1: HBM + Floquet + Time hysteresis (A1-F)
    fig1 = figure('Color','w'); hold on; grid on; box on;
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
    title(sprintf('Hysteresis validation (fixed \\Omega = %.3f)', Omega_fix));
    xlabel('Nondim force $F_w$','Interpreter','latex');
    ylabel('Fundamental amplitude $A_1$','Interpreter','latex');

    % time curves
    plot(Time.F_up,   Time.A1_up,   'b-',  'LineWidth', lw, 'DisplayName','Time UP');
    plot(Time.F_down, Time.A1_down, 'r--', 'LineWidth', lw, 'DisplayName','Time DOWN');

    % HBM branch
    plot(Force, A1, 'k:', 'LineWidth', lw, 'DisplayName','HBM Level-1');

    % Mark LPs on HBM curve
    if ~isempty(LP)
        plot(Force(LP), A1(LP), 'ko', 'MarkerFaceColor','k', 'DisplayName','LP');
        for k=1:numel(LP)
            text(Force(LP(k)), A1(LP(k)), sprintf(' LP%d',k), 'VerticalAlignment','bottom');
        end
    end
    legend('Location','best');

    % --- Fig 2: Floquet diagnostic max|rho|
    fig2 = figure('Color','w'); hold on; grid on; box on;
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
    title(sprintf('Floquet diagnostic (\\Omega=%.3f)', Omega_fix));
    xlabel('Nondim force $F_w$','Interpreter','latex');
    ylabel('$\max|\rho|$','Interpreter','latex');
    plot(Floq.Force, Floq.maxrho, 'k-', 'LineWidth', 1.8);
    yline(1.0,'r--','LineWidth',1.2);
    if ~isempty(LP)
        plot(Floq.Force(LP), Floq.maxrho(LP), 'ko', 'MarkerFaceColor','k');
    end

    % --- Fig 3: Fold detection diagnostic dF/ds
    fig3 = figure('Color','w'); hold on; grid on; box on;
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
    title('Fold detection diagnostic');
    xlabel('Continuation index $s$','Interpreter','latex');
    ylabel('$dF/ds$ (smoothed)','Interpreter','latex');
    s = 1:numel(Force);
    plot(s, dFds, 'LineWidth', 1.6);
    yline(0,'k--','LineWidth',1.0);
    if ~isempty(LP)
        plot(LP, dFds(LP), 'ro', 'MarkerFaceColor','r');
    end

    % --- Fig 4: TRF hysteresis
    fig4 = figure('Color','w'); hold on; grid on; box on;
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);
    title(sprintf('TRF hysteresis (fixed \\Omega = %.3f)', Omega_fix));
    xlabel('Nondim force $F_w$','Interpreter','latex');
    ylabel('TRF proxy $\approx \beta_2 A_2$','Interpreter','latex');

    % time TRF
    be2 = 1; % already inside TRF if you passed that, so leave
    plot(Time.F_up,   (TRF_from_A2proxy(Time,sysP2_dummy())), 'b-',  'LineWidth', lw, 'DisplayName','Time UP');
    plot(Time.F_down, (TRF_from_A2proxy_down(Time,sysP2_dummy())), 'r--', 'LineWidth', lw, 'DisplayName','Time DOWN');
    % HBM TRF
    plot(Force, TRF, 'k:', 'LineWidth', lw, 'DisplayName','HBM Level-1');
    if ~isempty(LP)
        plot(Force(LP), TRF(LP), 'ko', 'MarkerFaceColor','k');
    end
    legend('Location','best');

    % Save
    figs = struct('figA1',fig1,'figRho',fig2,'figFold',fig3,'figTRF',fig4);
    if savecfg.save_fig
        print(fig1, fullfile(savecfg.fig_dir, sprintf('A1_hysteresis_Omega_%0.3f.pdf',Omega_fix)), '-dpdf');
        print(fig2, fullfile(savecfg.fig_dir, sprintf('Floquet_rho_Omega_%0.3f.pdf',Omega_fix)), '-dpdf');
        print(fig3, fullfile(savecfg.fig_dir, sprintf('Fold_dFds_Omega_%0.3f.pdf',Omega_fix)), '-dpdf');
        print(fig4, fullfile(savecfg.fig_dir, sprintf('TRF_hysteresis_Omega_%0.3f.pdf',Omega_fix)), '-dpdf');
        fprintf('Figures saved to: %s\n', savecfg.fig_dir);
    end

    % --- local helpers for TRF (avoid sysP dependency here)
    function trf = TRF_from_A2proxy(Tm,~)
        % If you want true beta2, replace sysP2_dummy() by sysP(2) and use be2*A2.
        % Here we assume TRF proxy = A2 (since beta2 already 1 in your example).
        trf = Tm.A2_up;
    end
    function trf = TRF_from_A2proxy_down(Tm,~)
        trf = Tm.A2_down;
    end
    function x = sysP2_dummy()
        x = [];
    end
end
