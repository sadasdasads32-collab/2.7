clear; clc; close all;

global Fw FixedOmega
FixedOmega = [];      % FRF 扫频模式

%% ===== 固定工况参数（你指定的） =====
mu     = 0.2;
al1    = 0.01;
ga1    = 1.5;     % hat{gamma}_1
ze1    = 0.005;
be1    = 1.0;
be2    = 1.0;

Fw = 0.005;        % 固定外力（无量纲 Fw）

% ---- 新增：电阻无量纲参数 sigma（总等效电阻强度） ----
sigma0 = 1.0;      % 你可以用它做 VNIC 调控：sigma = (R0+Rext-Rvnic)/sqrt(kv1*m1)

W_plot_lim = [0.2 10];

%% ===== 三个对照 Case：lambda / 电路参数不同 =====
cases(1).name  = 'Case 1: Open circuit (\lambda=0)';
cases(1).lam   = 0.0;          % 断开耦合
cases(1).kap_e = 0.05;
cases(1).kap_c = 1.0;
cases(1).sigma = sigma0;       % lam=0 时不影响机械，但保持一致写法

cases(2).name  = 'Case 2: Resistive-like (sigma-damping only)';
cases(2).lam   = 0.5;          % 有耦合
cases(2).kap_e = 1e-6;         % 近似去掉 L（避免二阶动态）
cases(2).kap_c = 1e-6;         % 近似去掉 C
cases(2).sigma = sigma0;       % 关键：只保留“阻性/阻尼通道”

cases(3).name  = 'Case 3: RLC shaping (\kappa_e>0,\kappa_c>0)';
cases(3).lam   = 0.5;
cases(3).kap_e = 0.05;
cases(3).kap_c = 1.0;
cases(3).sigma = sigma0;

%% ===== 逐工况跑 FRF =====
results = struct([]);

for ic = 1:numel(cases)

    lam   = cases(ic).lam;
    kap_e = cases(ic).kap_e;
    kap_c = cases(ic).kap_c;
    sigma = cases(ic).sigma;

    % sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma]
    sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma];

    fprintf('\n===============================================\n');
    fprintf('%s\n', cases(ic).name);
    fprintf('mu=%.3f, al1=%.3f, ga1=%.3f, ze1=%.4f, be1=%.2f, be2=%.2f,\n', ...
        mu, al1, ga1, ze1, be1, be2);
    fprintf('lam=%.3f, kap_e=%.3e, kap_c=%.3e, sigma=%.3f, Fw=%.4f\n', ...
        lam, kap_e, kap_c, sigma, Fw);
    fprintf('===============================================\n');

    FixedOmega = [];
    x_mrc = FRF(sysP);              % 16 x N, last row Omega

    W  = x_mrc(end,:);
    A1 = hypot(x_mrc(2,:), x_mrc(3,:));    % primary fundamental
    A2 = hypot(x_mrc(7,:), x_mrc(8,:));    % secondary fundamental
    TRF = be2 * A2;                         % proxy TRF

    % 2DOF evidence metrics
    Arel  = hypot(x_mrc(2,:) - x_mrc(7,:), x_mrc(3,:) - x_mrc(8,:));
    ratio = A2 ./ max(A1, 1e-12);

    [pkA1, idx] = max(A1);
    fprintf('Peak A1 = %.6f at Omega = %.6f\n', pkA1, W(idx));

    results(ic).name  = cases(ic).name;
    results(ic).W     = W;
    results(ic).A1    = A1;
    results(ic).A2    = A2;
    results(ic).TRF   = TRF;
    results(ic).Arel  = Arel;
    results(ic).ratio = ratio;
    results(ic).pkA1  = pkA1;
    results(ic).Wpk   = W(idx);
end

%% ===== Figure 1：A1-FRF 对照 =====
figure(1); clf; set(gcf,'Color','w'); hold on; grid on; box on;
for ic = 1:numel(results)
    plot(results(ic).W, results(ic).A1, 'LineWidth', 1.9);
    plot(results(ic).Wpk, results(ic).pkA1, 'o', 'MarkerSize', 6, ...
         'LineWidth', 1.2, 'HandleVisibility','off');
end
xlim(W_plot_lim);
xlabel('\Omega'); ylabel('A_1 (fundamental)');
title('Figure 1: Primary FRF (A_1) — Circuit Comparison');
legend({results.name}, 'Location', 'best');

%% ===== Figure 2：TRF 对照 =====
figure(2); clf; set(gcf,'Color','w'); hold on; grid on; box on;
for ic = 1:numel(results)
    plot(results(ic).W, results(ic).TRF, 'LineWidth', 1.9);
end
xlim(W_plot_lim);
xlabel('\Omega'); ylabel('TRF \approx \beta_2 A_2');
title('Figure 2: TRF proxy — Circuit Comparison');
legend({results.name}, 'Location', 'best');

%% ===== Figure 3：相对位移（log） =====
figure(3); clf; set(gcf,'Color','w'); hold on; grid on; box on;
for ic = 1:numel(results)
    semilogy(results(ic).W, results(ic).Arel, 'LineWidth', 1.9);
end
xlim(W_plot_lim);
xlabel('\Omega'); ylabel('|X_1 - X_2| (fundamental, log)');
title('Figure 3: Relative Motion FRF (Log) — Circuit Comparison');
legend({results.name}, 'Location', 'best');

%% ===== Figure 4：幅值比 A2/A1 =====
figure(4); clf; set(gcf,'Color','w'); hold on; grid on; box on;
for ic = 1:numel(results)
    plot(results(ic).W, results(ic).ratio, 'LineWidth', 1.9);
end
xlim(W_plot_lim);
xlabel('\Omega'); ylabel('A_2 / A_1');
title('Figure 4: Mode-shape indicator (A_2/A_1) — Circuit Comparison');
legend({results.name}, 'Location', 'best');

%% ===== 总结打印 =====
fprintf('\n==================== SUMMARY ====================\n');
for ic = 1:numel(results)
    fprintf('%s:  Peak A1=%.6f @ Omega=%.6f\n', results(ic).name, results(ic).pkA1, results(ic).Wpk);
end
fprintf('=================================================\n');
