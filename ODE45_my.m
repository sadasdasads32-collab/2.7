clear; clc; close all;
%% HBM vs ODE45 硬验证专用程序（含 sigma 的一致性验证）
% 目标：
% 1) 用 fsolve 解 HBM（1+3次谐波）在指定 (Omega, Fw) 下的周期解
% 2) 用 ODE45 时域积分得到稳态响应
% 3) 对比幅值 + 波形重构，给出可写入论文的方法验证图

%% -----------------------------
% 1) 参数设置（与你主程序一致）
% -----------------------------
P.mu    = 0.2;
P.al1   = 0.01;
P.ga1   = 1.50;
P.ze1   = 0.005;
P.be1   = 1.0;
P.be2   = 1.0;
P.lam   = 0.5;
P.kap_e = 0.05;
P.kap_c = 1.0;
P.sigma = 1.0;   % <<< NIC调控：sigma（先用1回归验证）

% sysP 顺序（与你改过的 nondim_temp2 一致！）
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma]
sysP = [P.be1, P.be2, P.mu, P.al1, P.ga1, P.ze1, P.lam, P.kap_e, P.kap_c, P.sigma];

% --- 选择验证点（建议先选稳定的下分支点） ---
Test_Omega = 1.976538;  % 例如你Level-1固定频率点（别随便用5.33，先用你已验证的）
Test_Force = 0.5;       % Fw（无量纲力幅）——你现在论文定义为 F0/(m1 g)

fprintf('===============================================\n');
fprintf('HBM vs ODE45 硬验证开始\n');
fprintf('目标: Omega = %.6f, Fw = %.6f, sigma = %.3f\n', Test_Omega, Test_Force, P.sigma);
fprintf('===============================================\n');

%% -----------------------------
% 2) HBM 求解（Frequency Domain）
% -----------------------------
fprintf('[Step 1] 正在计算 HBM 代数解 (1st+3rd harmonics)...\n');

% 初值：给一点点基波cos幅，利于收敛到低幅分支
y_guess = zeros(15,1);
y_guess(2) = 0.05;

% 让 nondim_temp2 进入“定频扫力”模式：
% FixedOmega 非空 -> W=FixedOmega, y(16)=Fw
global FixedOmega
FixedOmega = Test_Omega;

% fsolve 只解 15 个系数，Fw 固定为 Test_Force
fun = @(y15) hbm_residual_15(y15, sysP, Test_Force);

options = optimoptions('fsolve', ...
    'Display','iter', ...
    'FunctionTolerance', 1e-12, ...
    'StepTolerance', 1e-12, ...
    'OptimalityTolerance', 1e-12, ...
    'MaxIterations', 200, ...
    'MaxFunctionEvaluations', 5000);

[y_hbm, fval, exitflag] = fsolve(fun, y_guess, options);

Res_Norm = norm(fval);
Amp_HBM  = hypot(y_hbm(2), y_hbm(3));  % 主质量基波幅值 A1

fprintf('   -> HBM 结束. ExitFlag = %d\n', exitflag);
fprintf('   -> 代数残差 ||R|| = %.4e\n', Res_Norm);
fprintf('   -> HBM 预测 A1  = %.6f\n', Amp_HBM);

%% -----------------------------
% 3) ODE45 时域仿真（Time Domain）
% -----------------------------
fprintf('[Step 2] 正在运行 ODE45 时域积分...\n');

T = 2*pi/Test_Omega;
tspan = [0, 800];      % 先跑到800（一般够），不够再加
y0 = zeros(6,1);       % 从0启动通常会落到下分支（若你要上分支需用不同初值）

opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);

[t, y_time] = ode45(@(t,y) sys_ode_sigma(t, y, sysP, Test_Omega, Test_Force), tspan, y0, opts);

% 截取最后 30 个周期
idx_steady = t > (t(end) - 30*T);
t_ss  = t(idx_steady);
x1_ss = y_time(idx_steady, 1);

Amp_ODE = (max(x1_ss) - min(x1_ss))/2;
fprintf('   -> ODE45 稳态幅值 = %.6f\n', Amp_ODE);

%% -----------------------------
% 4) 误差
% -----------------------------
Error = abs(Amp_ODE - Amp_HBM) / max(Amp_HBM, 1e-12) * 100;
fprintf('-----------------------------------------------\n');
fprintf('验证结论: 相对误差 = %.2f%%\n', Error);
if Error < 1.0
    fprintf('STATUS: [PERFECT MATCH] HBM 与时域高度一致。\n');
elseif Error < 3.0
    fprintf('STATUS: [GOOD] 误差可接受（可能因更高次谐波/瞬态未完全消失）。\n');
else
    fprintf('STATUS: [CHECK NEEDED] 误差偏大：建议加谐波阶次/加长积分/换初值。\n');
end
fprintf('===============================================\n');

%% -----------------------------
% 5) 画图（论文可用）
% -----------------------------
figure(200); clf; set(gcf,'Color','w');

% (a) 时域波形与HBM包络
subplot(2,1,1);
plot(t_ss, x1_ss, 'b-', 'LineWidth', 1.5); hold on;
yline(+Amp_HBM, 'r--', 'LineWidth', 2);
yline(-Amp_HBM, 'r--', 'LineWidth', 2);
xlim([t_ss(1), t_ss(1)+5*T]);
xlabel('Time \tau'); ylabel('\xi_1');
title(sprintf('Validation: Time history (Fw=%.3f, \\Omega=%.3f, \\sigma=%.2f)', Test_Force, Test_Omega, P.sigma));
legend('ODE45 (time-domain)', 'HBM envelope', 'Location','best');
grid on; set(gca,'FontSize',12);

% (b) HBM重构波形 vs ODE45
subplot(2,1,2);
phase = Test_Omega * t_ss;
x1_rec = y_hbm(1) + ...
         y_hbm(2)*cos(phase) + y_hbm(3)*sin(phase) + ...
         y_hbm(4)*cos(3*phase) + y_hbm(5)*sin(3*phase);

plot(t_ss, x1_ss, 'b', 'LineWidth', 2.2); hold on;
plot(t_ss, x1_rec, 'r--', 'LineWidth', 2);
xlim([t_ss(1), t_ss(1)+3*T]);
xlabel('Time \tau'); ylabel('\xi_1');
title('Detail comparison: ODE45 vs HBM reconstruction (1st+3rd)');
legend('ODE45', 'HBM recon', 'Location','best');
grid on; set(gca,'FontSize',12);


%% ============================================================
%  Local functions
% ============================================================

function R15 = hbm_residual_15(y15, sysP, Fw_fixed)
% 把 15未知 + 1个参数Fw 拼成 nondim_temp2 的 16x1 输入
    y16 = [y15(:); Fw_fixed];
    R15 = nondim_temp2(y16, sysP);
end


function dydt = sys_ode_sigma(t, y, sysP, W, Fw)
% 与论文无量纲方程完全一致（含 sigma）
% 状态 y = [x1, x1d, x2, x2d, q, qd]
    be1   = sysP(1);
    be2   = sysP(2);
    mu    = sysP(3);
    al1   = sysP(4);
    ga1   = sysP(5);
    ze1   = sysP(6);
    lam   = sysP(7);
    kap_e = sysP(8);
    kap_c = sysP(9);
    sigma = sysP(10);   % <<< 关键：sigma进入Q'项

    x1  = y(1); x1d = y(2);
    x2  = y(3); x2d = y(4);
    q   = y(5); qd  = y(6);

    dydt = zeros(6,1);

    % 主质量：x1'' + ... = Fw*cos(W t)
    dydt(1) = x1d;
    dydt(2) = Fw*cos(W*t) - (2*ze1*(x1d-x2d) + be1*(x1-x2) + al1*x1 + ga1*x1^3);

    % 副质量：mu*x2'' + ... = lam*Q'
    dydt(3) = x2d;
    mech_terms = 2*ze1*(x2d-x1d) + be1*(x2-x1) + be2*x2;
    dydt(4) = (-mech_terms + lam*qd)/mu;

    % 电路：kap_e*Q'' + sigma*Q' + kap_c*Q = -x2'
    dydt(5) = qd;
    dydt(6) = (-x2d - sigma*qd - kap_c*q)/kap_e;
end
