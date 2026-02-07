clear; clc; close all;

global Fw FixedOmega
FixedOmega = [];      % 扫频模式（FRF里用 mu 代表 Omega）

%% =========================
% 0) 基准参数（你验证通过那套）
% =========================
base.mu    = 0.2;
base.al1   = 0.01;
base.ze1   = 0.005;
base.be1   = 1.0;
base.be2   = 1.0;

% 机电耦合
base.lam   = 0.5;     % 仅对 “非开路” case 生效

% RLC 参数（你的论文定义：kappa_e>0, kappa_c>0）
base.kap_e = 0.05;
base.kap_c = 1.0;

% 激励幅值（FRF中固定）
base.Fw    = 0.5;

% 扫频范围（只用于画图 xlim；FRF内部你已经扫到 10）
plot_xlim = [0.2 10];

%% =========================
% 1) Case 组装：线性/非线性 × 电路三对照
% =========================
% 非线性强度
NL = { ...
    struct('ga1', 0.0, 'tag', 'Linear (\gamma_1=0)'), ...
    struct('ga1', 1.5, 'tag', 'Nonlinear (\gamma_1=1.5)') ...
};

% 电路三对照（你现在最想要的那套）
CKT = { ...
    struct('mode','open',   'tag','Open circuit (\lambda=0)'), ...
    struct('mode','damp',   'tag','Resistive-like (pure damping approx)'), ...
    struct('mode','rlc',    'tag','RLC shaping (\kappa_e>0,\kappa_c>0)') ...
};

% 预分配结果容器
Results = struct([]);
k = 0;

%% =========================
% 2) 批量跑 FRF
% =========================
fprintf('================ Batch FRF Start ================\n');
for i = 1:numel(NL)
    for j = 1:numel(CKT)
        k = k + 1;

        % --- 组 sysP ---
        p = base;                 % 拷贝基准
        p.ga1 = NL{i}.ga1;        % 线性/非线性
        p = applyCircuitMode(p, CKT{j}.mode);  % 电路模式

        % 设置全局激励幅值
        Fw = p.Fw;
        FixedOmega = [];          % 确保扫频

        sysP = [p.be1, p.be2, p.mu, p.al1, p.ga1, p.ze1, p.lam, p.kap_e, p.kap_c];

        fprintf('[%d] Running: %s + %s, Fw=%.3f\n', k, NL{i}.tag, CKT{j}.tag, p.Fw);

        x_mrc = FRF(sysP);  % 16 x N, last row = Omega

        % --- 提取指标 ---
        W  = x_mrc(end,:);
        A1 = hypot(x_mrc(2,:), x_mrc(3,:));          % 主质量基波
        A2 = hypot(x_mrc(7,:), x_mrc(8,:));          % 副质量基波

        % 近似地基反力传递（你当前定义）
        TRF = p.be2 * A2;

        % 相对位移基波（X1-X2）
        Arel = hypot(x_mrc(2,:)-x_mrc(7,:), x_mrc(3,:)-x_mrc(8,:));

        % 形状指标
        ratio = A2 ./ max(A1, 1e-12);  % 防止除0

        % --- 存储 ---
        Results(k).W     = W;
        Results(k).A1    = A1;
        Results(k).TRF   = TRF;
        Results(k).Arel  = Arel;
        Results(k).ratio = ratio;
        Results(k).name  = sprintf('%s | %s', NL{i}.tag, CKT{j}.tag);

        % 峰值信息
        [pkA1, idx] = max(A1);
        Results(k).pkA1 = pkA1;
        Results(k).pkW  = W(idx);

        fprintf('    Peak A1=%.4f at Omega=%.4f\n', pkA1, W(idx));
    end
end
fprintf('================ Batch FRF End ==================\n\n');

%% =========================
% 3) 画图：四张对照图（推荐论文结构）
% =========================
% 为了图不乱：用颜色区分电路，用线型区分线性/非线性
% 线性：实线；非线性：虚线
cmap = lines(numel(CKT));

% --- Figure 1: A1 ---
figure(1); clf; set(gcf,'Color','w');
hold on; grid on;
title('Figure 1: Primary FRF Comparison (A_1)');
xlabel('\Omega'); ylabel('A_1 (fundamental)');
xlim(plot_xlim);

for i = 1:numel(NL)
    for j = 1:numel(CKT)
        idx = (i-1)*numel(CKT) + j;
        ls = pickLineStyle(NL{i}.ga1);
        plot(Results(idx).W, Results(idx).A1, 'LineWidth', 1.8, ...
            'Color', cmap(j,:), 'LineStyle', ls);
    end
end
legend(makeLegend(NL, CKT), 'Location', 'best');

% --- Figure 2: TRF ---
figure(2); clf; set(gcf,'Color','w');
hold on; grid on;
title('Figure 2: Approx. Force Transmissibility Comparison (TRF \approx \beta_2 A_2)');
xlabel('\Omega'); ylabel('TRF \approx \beta_2 A_2');
xlim(plot_xlim);

for i = 1:numel(NL)
    for j = 1:numel(CKT)
        idx = (i-1)*numel(CKT) + j;
        ls = pickLineStyle(NL{i}.ga1);
        plot(Results(idx).W, Results(idx).TRF, 'LineWidth', 1.8, ...
            'Color', cmap(j,:), 'LineStyle', ls);
    end
end
legend(makeLegend(NL, CKT), 'Location', 'best');

% --- Figure 3: Relative motion |X1-X2| ---
figure(3); clf; set(gcf,'Color','w');
hold on; grid on;
title('Figure 3: Relative Motion FRF (|X_1-X_2|, Fundamental, Log Scale)');
xlabel('\Omega'); ylabel('|X_1-X_2| (fundamental, log)');
xlim(plot_xlim);
set(gca,'YScale','log');

for i = 1:numel(NL)
    for j = 1:numel(CKT)
        idx = (i-1)*numel(CKT) + j;
        ls = pickLineStyle(NL{i}.ga1);
        semilogy(Results(idx).W, Results(idx).Arel, 'LineWidth', 1.8, ...
            'Color', cmap(j,:), 'LineStyle', ls);
    end
end
legend(makeLegend(NL, CKT), 'Location', 'best');

% --- Figure 4: A2/A1 ---
figure(4); clf; set(gcf,'Color','w');
hold on; grid on;
title('Figure 4: Mode-shape Indicator (Amplitude Ratio A_2/A_1)');
xlabel('\Omega'); ylabel('A_2/A_1');
xlim(plot_xlim);

for i = 1:numel(NL)
    for j = 1:numel(CKT)
        idx = (i-1)*numel(CKT) + j;
        ls = pickLineStyle(NL{i}.ga1);
        plot(Results(idx).W, Results(idx).ratio, 'LineWidth', 1.8, ...
            'Color', cmap(j,:), 'LineStyle', ls);
    end
end
legend(makeLegend(NL, CKT), 'Location', 'best');

%% =========================
% 4) 控制台输出：每个 case 的峰值汇总（便于写论文）
% =========================
fprintf('---- Peak Summary (A1) ----\n');
for idx = 1:numel(Results)
    fprintf('%2d) %-55s : Peak A1=%.4f @ Omega=%.4f\n', ...
        idx, Results(idx).name, Results(idx).pkA1, Results(idx).pkW);
end

%% =========================
% ======= Local functions =======
% =========================
function p = applyCircuitMode(p, mode)
% 电路模式映射（你现在论文里最清晰的三对照）
% open : lambda=0 (机电断开)
% damp : “纯阻尼近似”——用极小 kap_e + 极小 kap_c 来逼近（别设为0避免除0）
% rlc  : 保留 kap_e>0, kap_c>0（标准 RLC 整形）

    switch lower(mode)
        case 'open'
            p.lam = 0.0;

        case 'damp'
            % 关键：仍然保留耦合 lambda，但电路变成“快通道”近似粘性
            % 这不是唯一选择，但最不容易让程序崩
            p.kap_e = 1e-4;
            p.kap_c = 1e-4;

        case 'rlc'
            % 保留原设定（kap_e, kap_c 已在 base 里给好）
            % 这里只是显式写一下，方便读代码
            % p.kap_e = p.kap_e;
            % p.kap_c = p.kap_c;

        otherwise
            error('Unknown circuit mode: %s', mode);
    end
end

function ls = pickLineStyle(ga1)
% 线性/非线性用不同线型
    if abs(ga1) < 1e-12
        ls = '-';   % linear
    else
        ls = '--';  % nonlinear
    end
end

function L = makeLegend(NL, CKT)
% legend 文本：线型=NL，颜色=电路
% 为了不爆炸，只写 “线性/非线性 + 电路”
    L = cell(1, numel(NL)*numel(CKT));
    t = 0;
    for i = 1:numel(NL)
        for j = 1:numel(CKT)
            t = t + 1;
            L{t} = sprintf('%s, %s', NL{i}.tag, CKT{j}.tag);
        end
    end
end
