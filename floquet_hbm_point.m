function out = floquet_hbm_point(x15, sysP, Omega, Fw, opts)
%FLOQUET_HBM_POINT  Floquet stability of one HBM periodic solution.
%
% out = floquet_hbm_point(x15, sysP, Omega, Fw, opts)
% x15  : 15x1 HBM coefficients [x1(1:5), x2(1:5), q(1:5)]
% sysP : [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c]
% Omega: fixed nondimensional excitation frequency (scalar, >0)
% Fw   : nondimensional forcing amplitude (scalar)
% opts : (optional) struct fields:
%   .RelTol (1e-9), .AbsTol (1e-11)
%   .solver  ('auto'|'ode45'|'ode15s')
%   .MaxStep (optional)
%   .check_path (true)   % verify ode45 not shadowed
%
% Notes:
% - For forced (time-periodic) systems: stable iff max|rho| < 1.
% - State: s = [x1, x1d, x2, x2d, q, qd]'.

    if nargin < 5 || isempty(opts), opts = struct(); end
    opts = set_default(opts, 'RelTol', 1e-9);
    opts = set_default(opts, 'AbsTol', 1e-11);
    opts = set_default(opts, 'solver', 'auto');
    opts = set_default(opts, 'check_path', true);

    % --------- input checks (reviewer-proof) ----------
    x15 = x15(:);
    if numel(x15) ~= 15
        error('x15 must be 15x1, got %dx1.', numel(x15));
    end
    if ~isscalar(Omega) || ~isfinite(Omega) || Omega <= 0
        error('Omega must be a positive finite scalar. Got: %s', mat2str(Omega));
    end
    if ~isscalar(Fw) || ~isfinite(Fw)
        error('Fw must be a finite scalar. Got: %s', mat2str(Fw));
    end
    if numel(sysP) ~= 10
        error('sysP must be 1x9: [be1 be2 mu al1 ga1 ze1 lam kap_e kap_c].');
    end

    if opts.check_path
        % ode45 is an m-file, not builtin; ensure not shadowed by project files
        w = which('ode45','-all');
        if isempty(w)
            error('ode45 not found on path. Your MATLAB path is broken.');
        end
        % If the FIRST match is in your working folder, that is suspicious.
        % (Not a hard error, but warn loudly)
        if startsWith(string(w{1}), string(pwd))
            warning('ode45 is resolved to a file under current folder: %s. You may be shadowing MATLAB ode45.', w{1});
        end
    end

    % unpack
    mu    = sysP(3);
    kap_e = sysP(8);

    if abs(mu) < 1e-14
        error('mu is ~0 (m2/m1). This makes the mechanical subsystem singular.');
    end
    if abs(kap_e) < 1e-14
        error('kap_e is ~0. Electrical ODE becomes singular (DAE-like). Use reduced model or set kap_e>0.');
    end

    % initial state at tau=0 from HBM coefficients
    s0 = hb2state_tau0(x15, Omega);

    % integrate augmented variational system over one period
    n  = 6;
    T  = 2*pi/Omega;
    y0 = [s0; reshape(eye(n),[],1)];

    odeOpt = odeset('RelTol', opts.RelTol, 'AbsTol', opts.AbsTol);
    if isfield(opts,'MaxStep') && ~isempty(opts.MaxStep)
        odeOpt = odeset(odeOpt,'MaxStep',opts.MaxStep);
    end

    f = @(t,y) aug_ode(t,y,sysP,Omega,Fw);

    solver = lower(string(opts.solver));
    if solver == "auto"
        % Heuristic: if kap_e very small => stiffness likely
        if kap_e < 1e-2
            solver = "ode15s";
        else
            solver = "ode45";
        end
    end

    switch solver
        case "ode45"
            sol = ode45(f, [0 T], y0, odeOpt);
        case "ode15s"
            sol = ode15s(f, [0 T], y0, odeOpt);
        otherwise
            error('Unknown solver option: %s', solver);
    end

    yT   = deval(sol, T);
    PhiT = reshape(yT(n+1:end), n, n);

    rho = eig(PhiT);

    out.PhiT    = PhiT;
    out.rho     = rho;
    out.maxabs  = max(abs(rho));
    out.is_stable = (out.maxabs < 1.0); % forced system: strict criterion
end

% ===== helper: defaults =====
function s = set_default(s, name, val)
    if ~isfield(s,name) || isempty(s.(name))
        s.(name) = val;
    end
end

% ===== HB coefficients -> state at tau=0 =====
function s0 = hb2state_tau0(x15, Omega)
% Group format: [DC, c1, s1, c3, s3]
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

% ===== augmented ODE: [s; vec(Phi)]' =====
function dy = aug_ode(t, y, sysP, W, Fw)
    be1 = sysP(1);
    be2 = sysP(2);
    mu  = sysP(3);
    al1 = sysP(4);
    ga1 = sysP(5);
    ze1 = sysP(6);
    lam = sysP(7);
    kap_e = sysP(8);
    kap_c = sysP(9);

    n = 6;
    s = y(1:n);
    Phi = reshape(y(n+1:end), n, n);

    x1  = s(1); x1d = s(2);
    x2  = s(3); x2d = s(4);
    q   = s(5); qd  = s(6);

    % ---- forced system (consistent with your nondim equations) ----
    ds = zeros(6,1);
    ds(1) = x1d;
    ds(2) = Fw*cos(W*t) - (2*ze1*(x1d-x2d) + be1*(x1-x2) + al1*x1 + ga1*x1^3);

    ds(3) = x2d;
    mech  = 2*ze1*(x2d-x1d) + be1*(x2-x1) + be2*x2;
    ds(4) = (-mech + lam*qd)/mu;

    ds(5) = qd;
    ds(6) = (-x2d - qd - kap_c*q)/kap_e;

    % ---- analytic Jacobian J = d(ds)/d(s) ----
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
