% sysP = [be1 be2 mu al1 ga1 ze1 lam kap_e kap_c sigma]
% 例如你常用那套：
sysP = [1.0, 1.0, 0.2, 0.01, 1.5, 0.005, 0.5, 0.05, 1.0, 1.0];

cfg_time = struct();
cfg_time.F_min = 0.0;
cfg_time.F_max = 2.45;
cfg_time.dF    = 0.02;     % 先粗扫
cfg_time.N_trans = 200;
cfg_time.N_ss    = 30;

OUT = paper_final_nonlinear_stability(sysP, 0.5, +0.40, 0.005, cfg_time);
