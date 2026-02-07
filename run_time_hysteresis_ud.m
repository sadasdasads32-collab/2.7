%% Time-domain up/down sweep hysteresis validation (fixed Omega)
% Journal-style: step continuation in forcing with state carry-over.
% Requires: sys_ode_forced.m

% ---- Required inputs in workspace ----
% sysP      : [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c]
% Omega_fix : fixed nondimensional excitation frequency

assert(exist('sysP','var')==1, 'sysP not found in workspace.');
assert(exist('Omega_fix','var')==1, 'Omega_fix not found in workspace.');

% ---- Optional: HBM branch xt from Level-1 (16xM, last row = Fw) ----
has_xt = exist('xt','var')==1 && ~isempty(xt);

%% (A) Sweep settings
cfg.F_min   = 0.00;
cfg.F_max   = 2.45;     % match your continuation force range if desired
cfg.dF      = 0.02;     % time-domain step can be coarser; refine near folds

cfg.N_trans = 200;      % transient periods to discard (increase if slow convergence)
cfg.N_ss    = 30;       % periods used for amplitude measurement
cfg.max_step = 0.2;     % ode45 max step in tau (dimensionless time)

cfg.RelTol  = 1e-8;
cfg.AbsTol  = 1e-10;

cfg.use_last_state_as_ic = true;   % crucial for hysteresis capture

% If you already know a "stable interval" from Floquet, you can focus here:
% cfg.F_min = 0.8; cfg.F_max = 2.1;

%% (B) Build up/down force lists
F_up   = cfg.F_min:cfg.dF:cfg.F_max;
F_down = cfg.F_max:-cfg.dF:cfg.F_min;

%% (C) ODE options and time span per force
T = 2*pi/Omega_fix;
t_end = (cfg.N_trans + cfg.N_ss)*T;
tspan = [0, t_end];

odeOpt = odeset('RelTol',cfg.RelTol,'AbsTol',cfg.AbsTol,'MaxStep',cfg.max_step);

%% (D) Helpers: amplitude from last N_ss periods
amp_from_last_cycles = @(t,x) local_amp_last_cycles(t,x,Omega_fix,cfg.N_ss);

%% (E) Run UP sweep
fprintf('--- Time-domain UP sweep: %d points, Omega=%.6f ---\n', numel(F_up), Omega_fix);

A1_up = nan(size(F_up));
A2_up = nan(size(F_up));
y_end = zeros(6,1);  % start from rest (captures lower branch typically)

for k = 1:numel(F_up)
    Fw = F_up(k);
    f = @(t,y) sys_ode_forced(t,y,sysP,Omega_fix,Fw);

    sol = ode45(f, tspan, y_end, odeOpt);
    t  = sol.x(:);
    Y  = sol.y.';      % (Nt x 6)

    x1 = Y(:,1);
    x2 = Y(:,3);

    A1_up(k) = amp_from_last_cycles(t,x1);
    A2_up(k) = amp_from_last_cycles(t,x2);

    if cfg.use_last_state_as_ic
        y_end = Y(end,:).';
    end

    if mod(k, max(1,round(numel(F_up)/10)))==0
        fprintf('  UP %4d/%4d  Fw=%.3f  A1=%.4f\n', k, numel(F_up), Fw, A1_up(k));
    end
end

%% (F) Run DOWN sweep
fprintf('--- Time-domain DOWN sweep: %d points ---\n', numel(F_down));

A1_down = nan(size(F_down));
A2_down = nan(size(F_down));

% key: start DOWN from the final state of UP (locks onto upper branch if exists)
for k = 1:numel(F_down)
    Fw = F_down(k);
    f = @(t,y) sys_ode_forced(t,y,sysP,Omega_fix,Fw);

    sol = ode45(f, tspan, y_end, odeOpt);
    t  = sol.x(:);
    Y  = sol.y.'; 

    x1 = Y(:,1);
    x2 = Y(:,3);

    A1_down(k) = amp_from_last_cycles(t,x1);
    A2_down(k) = amp_from_last_cycles(t,x2);

    if cfg.use_last_state_as_ic
        y_end = Y(end,:).';
    end

    if mod(k, max(1,round(numel(F_down)/10)))==0
        fprintf('  DN %4d/%4d  Fw=%.3f  A1=%.4f\n', k, numel(F_down), Fw, A1_down(k));
    end
end

%% (G) Plot hysteresis (primary)
figure('Color','w'); hold on; grid on; box on;
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);

plot(F_up,   A1_up,   'b-',  'LineWidth',2.0, 'DisplayName','Time UP');
plot(F_down, A1_down, 'r--', 'LineWidth',2.0, 'DisplayName','Time DOWN');

if has_xt
    F_hbm = xt(end,:);
    A1_hbm = hypot(xt(2,:), xt(3,:));
    plot(F_hbm, A1_hbm, 'k:', 'LineWidth',2.0, 'DisplayName','HBM Level-1');
end

xlabel('Nondim force $F_w$','Interpreter','latex');
ylabel('Fundamental amplitude $A_1$','Interpreter','latex');
title(sprintf('Hysteresis validation (fixed $\\Omega=%.3f$)', Omega_fix), 'Interpreter','latex');
legend('Location','best','Interpreter','latex');

%% (H) Optional: TRF proxy (secondary)
be2 = sysP(2);
TRF_up   = be2 * A2_up;
TRF_down = be2 * A2_down;

figure('Color','w'); hold on; grid on; box on;
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1.0);

plot(F_up,   TRF_up,   'b-',  'LineWidth',2.0, 'DisplayName','Time UP');
plot(F_down, TRF_down, 'r--', 'LineWidth',2.0, 'DisplayName','Time DOWN');

xlabel('Nondim force $F_w$','Interpreter','latex');
ylabel('TRF proxy $\approx \beta_2 A_2$','Interpreter','latex');
title(sprintf('TRF hysteresis (fixed $\\Omega=%.3f$)', Omega_fix), 'Interpreter','latex');
legend('Location','best','Interpreter','latex');

fprintf('Done. (Tip) If loops look noisy -> increase N_trans/N_ss or reduce dF.\n');

%% ===================== Local function ======================
function A = local_amp_last_cycles(t, x, Omega, Nss)
% amplitude from last Nss cycles using half peak-to-peak
    T = 2*pi/Omega;
    t_cut = t(end) - Nss*T;
    idx = t >= t_cut;
    xs = x(idx);

    if numel(xs) < 50
        A = NaN;
        return;
    end
    A = 0.5*(max(xs) - min(xs));
end
