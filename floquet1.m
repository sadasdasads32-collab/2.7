% Requires: xt, sysP, FixedOmega already in workspace

Force = xt(end,:);
Omega = Omega_fix;   % 或 Omega = x_start(end);
assert(~isempty(Omega) && isscalar(Omega), 'Omega is empty. Check Omega_fix / x_start(end).');


stable = false(size(Force));
maxrho = zeros(size(Force));

opts.RelTol = 1e-9;
opts.AbsTol = 1e-11;
opts.use_builtin = true;  % protect against ode45 shadowing

for i = 1:numel(Force)
    x15 = xt(1:15,i);
    Fw  = Force(i);

    out = floquet_hbm_point(x15, sysP, Omega, Fw, opts);
    stable(i) = out.is_stable;
    maxrho(i) = out.maxabs;
end

A1 = hypot(xt(2,:), xt(3,:));

figure; hold on; grid on; box on; set(gcf,'Color','w');
plot(Force(stable),  A1(stable),  'b-',  'LineWidth', 2.0);
plot(Force(~stable), A1(~stable), 'r--', 'LineWidth', 2.0);
xlabel('Fw'); ylabel('A_1');
title(sprintf('Floquet stability (\\Omega=%.3f)', Omega));
legend('stable','unstable','Location','best');

Fw_stable = Force(stable);
fprintf('Stable Fw range approx: [%.4f, %.4f] (may be multi-interval)\n', ...
        min(Fw_stable), max(Fw_stable));

figure; hold on; grid on; box on; set(gcf,'Color','w');
plot(Force, maxrho, 'k-', 'LineWidth', 1.8);
yline(1.0,'r--','LineWidth',1.2);
xlabel('Fw'); ylabel('max|rho|');
title('Floquet diagnostic: max|rho|');
