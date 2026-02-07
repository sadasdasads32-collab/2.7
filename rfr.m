clear; clc; close all;

global Fw FixedOmega
FixedOmega = [];      % FRF 扫频模式
%功能 扫频FRF 输出传递曲线 证明系统是二自由度系统
%% 参数（你验证通过那套）
mu     = 0.2;
al1    = 0.01;
ga1    = 1.5;
ze1    = 0.005;
be1    = 1.0;
be2    = 1.0;
lam    = 0.5;
kap_e  = 0.05;
kap_c  = 1.0;

Fw = 0.005;
sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c];

%% 跑 FRF
x_mrc = FRF(sysP);              % 16 x N，最后一行是 Omega

%% 提取数据
W  = x_mrc(end,:);
A1 = hypot(x_mrc(2,:), x_mrc(3,:));    % 主质量基波幅值
A2 = hypot(x_mrc(7,:), x_mrc(8,:));    % 副质量基波幅值

% 近似“地基反力传递率”基波：F_base ≈ k2*z2 -> TRF ≈ beta2 * A2
TRF = be2 * A2;



%% 基本自检输出
[pkA1, idx] = max(A1);
fprintf('FRF done. size(x_mrc) = %dx%d\n', size(x_mrc,1), size(x_mrc,2));
fprintf('Omega range = %.3f -> %.3f\n', W(1), W(end));
fprintf('Peak A1 = %.4f at Omega = %.4f\n', pkA1, W(idx));
