%% run_123_steps.m
% Step 1: lam=0  (open circuit) -> mechanical baseline FRF
% Step 2: sweep ze1 (damping) to match "paper-like" level (~0.05)
% Step 3: lam=0.5 (circuit on) -> optimize electrical parameters (kap_e, kap_c, sigma)
clear; clc; close all;

global Fw FixedOmega
FixedOmega = [];
Fw = 0.005;   % 论文对标外力幅值（无量纲）


%% --------- Fixed mechanical parameters (as you said "this is suitable") ----------
be1 = 1.0;
be2 = 1.0;
mu  = 0.2;
al1 = 0.01;
ga1 = 1.5;

% you set ze1=0.005 initially, but Step2 will sweep it
ze1_init = 0.005;

% circuit switch (lam) will change by steps
lam_off = 0.0;     % Step1/2: open circuit for mechanical alignment
lam_on  = 0.5;     % Step3: circuit on

%% --------- Electrical parameters initial guess (for Step1/2 irrelevant) ----------
kap_e0 = 1.0;
kap_c0 = 1.0;
sigma0 = 0.2;

%% ========= Utility: run FRF and extract amplitudes =========
% Your x from FRF(sysP) is 16xN, last row is Omega.
% x1 = state(1:5) -> indices 1..5, fundamental at (2,3)
% x2 = state(6:10)-> indices 6..10, fundamental at (7,8)
get_FRF = @(sysP) FRF(sysP);

extract_A1A2 = @(x) deal( ...
    sqrt(x(2,:).^2 + x(3,:).^2), ...  % A1 fundamental amplitude (DOF1)
    sqrt(x(7,:).^2 + x(8,:).^2), ...  % A2 fundamental amplitude (DOF2)
    x(end,:) ...                      % Omega
);

%% =========================
% Step 1: Mechanical baseline (lam=0)
%% =========================
disp("===== STEP 1: Mechanical baseline (lam=0) =====");

sysP_step1 = [be1, be2, mu, al1, ga1, ze1_init, lam_off, kap_e0, kap_c0, sigma0];

x1 = get_FRF(sysP_step1);
[A1_1, A2_1, Om1] = extract_A1A2(x1);

figure;
plot(Om1, A1_1, 'LineWidth', 1.5); grid on;
xlabel('\Omega'); ylabel('A_1 (fundamental)');
title(sprintf('STEP1: A1 (lam=0), ze1=%.4g', ze1_init));

figure;
plot(Om1, A2_1, 'LineWidth', 1.5); grid on;
xlabel('\Omega'); ylabel('A_2 (fundamental)');
title(sprintf('STEP1: A2 (lam=0), ze1=%.4g', ze1_init));

%% =========================
% Step 2: Sweep ze1 to reach "paper-like" damping level
% (Practical: minimize A2 peak without destroying isolation too much)
%% =========================
disp("===== STEP 2: Sweep ze1 (still lam=0) =====");

ze_list = [0.005 0.01 0.02 0.05 0.08 0.1];   % you can refine later
metrics = zeros(numel(ze_list), 4);          % [ze, peakA1, peakA2, isoOmega]

figure; hold on; grid on;
xlabel('\Omega'); ylabel('A_2 (fundamental)');
title('STEP2: A2 vs Omega for different ze1 (lam=0)');

for i = 1:numel(ze_list)
    ze = ze_list(i);
    sysP = [be1, be2, mu, al1, ga1, ze, lam_off, kap_e0, kap_c0, sigma0];
    x = get_FRF(sysP);
    [A1, A2, Om] = extract_A1A2(x);

    peakA1 = max(A1);
    peakA2 = max(A2);

    % simple isolation-start estimate: first Omega where A2 < 1 (if exists)
    isoOmega = NaN;
    idx = find(A2 < 1, 1, 'first');
    if ~isempty(idx), isoOmega = Om(idx); end

    metrics(i,:) = [ze, peakA1, peakA2, isoOmega];
    plot(Om, A2, 'LineWidth', 1.2, 'DisplayName', sprintf('\\zeta_{eq}~ze1=%.3g', ze));
end
legend('show');

disp("STEP2 summary: [ze1, peakA1, peakA2, isoOmega(A2<1)]");
disp(metrics);

% pick best ze1 by minimizing peakA2 (you can change criterion)
[~, bestIdx] = min(metrics(:,3));
ze1_best = metrics(bestIdx, 1);
fprintf("STEP2 chosen ze1_best = %.6g (min peakA2)\n", ze1_best);

%% =========================
% Step 3: Turn on circuit (lam=0.5), optimize electrical params
% We optimize (omega_e, zeta_e, kap_e) or directly (kap_e, kap_c, sigma).
% Here: optimize (omega_e, zeta_e) with kap_e fixed=1 for stability/simplicity.
%% =========================
disp("===== STEP 3: Circuit ON (lam=0.5) + optimize electrical params =====");

% --- Objective: minimize peak of A2 over the sweep (and add penalty for instability/fail)
% We'll parameterize by (omega_e, zeta_e) and set:
% kap_e = 1
% kap_c = kap_e * omega_e^2
% sigma = 2*zeta_e*sqrt(kap_e*kap_c)

kap_e_fixed = 1.0;

obj_fun = @(p) objective_A2_peak( ...
    p, be1, be2, mu, al1, ga1, ze1_best, lam_on, kap_e_fixed);

% initial guess: omega_e around 1~3, zeta_e moderate
p0 = [1.5, 0.2];         % [omega_e, zeta_e]
lb = [0.2, 0.01];
ub = [5.0, 1.0];

% use fminsearch with a simple bound wrapper (no toolboxes needed)
p_opt = fminsearch(@(p) bound_wrap(obj_fun, p, lb, ub), p0);

omega_e_opt = clamp(p_opt(1), lb(1), ub(1));
zeta_e_opt  = clamp(p_opt(2), lb(2), ub(2));

kap_c_opt = kap_e_fixed * omega_e_opt^2;
sigma_opt = 2*zeta_e_opt*sqrt(kap_e_fixed*kap_c_opt);

fprintf("STEP3 optimum: omega_e=%.4f, zeta_e=%.4f => kap_e=%.3f, kap_c=%.4f, sigma=%.4f\n", ...
    omega_e_opt, zeta_e_opt, kap_e_fixed, kap_c_opt, sigma_opt);

sysP_step3 = [be1, be2, mu, al1, ga1, ze1_best, lam_on, kap_e_fixed, kap_c_opt, sigma_opt];

x3 = get_FRF(sysP_step3);
[A1_3, A2_3, Om3] = extract_A1A2(x3);

figure;
plot(Om3, A2_3, 'LineWidth', 1.5); grid on;
xlabel('\Omega'); ylabel('A_2 (fundamental)');
title(sprintf('STEP3: A2 with circuit ON | omega_e=%.3f, zeta_e=%.3f', omega_e_opt, zeta_e_opt));

figure;
plot(Om3, A1_3, 'LineWidth', 1.5); grid on;
xlabel('\Omega'); ylabel('A_1 (fundamental)');
title('STEP3: A1 with circuit ON');

disp("DONE.");

%% ======== local functions (keep in same file, MATLAB allows this) =========
function J = objective_A2_peak(p, be1, be2, mu, al1, ga1, ze1, lam, kap_e)
    omega_e = p(1);
    zeta_e  = p(2);

    % safety clamp
    if omega_e <= 0 || zeta_e <= 0
        J = 1e6; return;
    end

    kap_c = kap_e * omega_e^2;
    sigma = 2*zeta_e*sqrt(kap_e*kap_c);

    sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma];

    try
        x = FRF(sysP);
        A2 = sqrt(x(7,:).^2 + x(8,:).^2);

        % main objective: minimize peak A2
        peakA2 = max(A2);

        % mild regularization to avoid extreme damping
        J = peakA2 + 0.02*sigma;

        % hard penalty if NaN/Inf
        if ~isfinite(J), J = 1e6; end
    catch
        J = 1e6; % failed solve -> heavy penalty
    end
end

function y = bound_wrap(fun, p, lb, ub)
    % clamp into bounds then evaluate
    pc = p;
    for k=1:numel(p)
        pc(k) = clamp(p(k), lb(k), ub(k));
    end
    y = fun(pc);
end

function v = clamp(x, a, b)
    v = min(max(x, a), b);
end
fprintf('STEP1 peak A1=%.4g, peak A2=%.4g\n', max(A1_1), max(A2_1));
