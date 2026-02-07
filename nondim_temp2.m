function z = nondim_temp2(y, sysP)
%% HBM residual for nondimensional coupled system (with sigma)
% y: 16x1 -> 15 HBM coeffs + 1 parameter (Omega for FRF, or Fw for L1)
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma]

    global Fw FixedOmega

    if numel(y) ~= 16
        error('nondim_temp2 expects y to be 16x1: 15 states + 1 parameter.');
    end

    if numel(sysP) ~= 10
        error('nondim_temp2 expects sysP to be 10x1: [.., kap_c, sigma].');
    end

    state = y(1:15);

    if isempty(FixedOmega)
        % FRF: parameter is Omega
        W = y(16);
        current_Fw = Fw;
    else
        % Force continuation: parameter is force amplitude
        W = FixedOmega;
        current_Fw = y(16);
    end

    % ---- unpack params (10) ----
    be1    = sysP(1);
    be2    = sysP(2);
    mu_mass= sysP(3);
    al1    = sysP(4);
    ga1    = sysP(5);
    ze1    = sysP(6);
    lam    = sysP(7);
    kap_e  = sysP(8);
    kap_c  = sysP(9);
    sigma  = sysP(10);

    if kap_e <= 0
        error('kap_e must be > 0 for the circuit ODE/HBM.');
    end

    % ---- group coeffs ----
    x1 = state(1:5);
    x2 = state(6:10);
    q  = state(11:15);

    % ---- precompute ----
    W2 = W*W;
    W_ze1_2 = 2*ze1*W;

    % ---- residuals ----
    R1 = hbm_op_primary(x1, x2, W, W2, W_ze1_2, be1, ze1, al1, ga1);
    R1(2) = R1(2) - current_Fw;  % forcing enters cosine fundamental

    R2 = hbm_op_secondary(x2, x1, q, W, W2, W_ze1_2, be1, be2, mu_mass, lam, ze1);

    % IMPORTANT: sigma enters circuit damping term
    R3 = hbm_op_circuit(q, x2, W, W2, kap_e, kap_c, sigma);

    z = [R1; R2; R3];
end

% ==========================================================
function Res = hbm_op_primary(u, v, W, W2, W_ze1_2, be1, ze1, al1, ga1)
    Res = zeros(5,1);

    u_sq_sum = u(2)^2 + u(3)^2 + u(4)^2 + u(5)^2;
    u1_sq = u(1)^2;

    % DC
    Res(1) = be1*(u(1)-v(1)) + al1*u(1) + ga1*(u1_sq*u(1) + 1.5*u(1)*u_sq_sum);

    % 1st harmonic
    term1 = 3*u1_sq*u(2) + 0.75*u(2)*(u(2)^2 + u(3)^2 + 2*u(4)^2 + 2*u(5)^2);
    Res(2) = -W2*u(2) + W_ze1_2*(u(3)-v(3)) + be1*(u(2)-v(2)) + al1*u(2) + ga1*term1;

    term2 = 3*u1_sq*u(3) + 0.75*u(3)*(u(2)^2 + u(3)^2 + 2*u(4)^2 + 2*u(5)^2);
    Res(3) = -W2*u(3) - W_ze1_2*(u(2)-v(2)) + be1*(u(3)-v(3)) + al1*u(3) + ga1*term2;

    % 3rd harmonic
    term3 = 3*u1_sq*u(4) + 0.75*u(4)*(2*u(2)^2 + 2*u(3)^2 + u(4)^2 + u(5)^2);
    Res(4) = -9*W2*u(4) + 6*ze1*W*(u(5)-v(5)) + be1*(u(4)-v(4)) + al1*u(4) + ga1*term3;

    term4 = 3*u1_sq*u(5) + 0.75*u(5)*(2*u(2)^2 + 2*u(3)^2 + u(4)^2 + u(5)^2);
    Res(5) = -9*W2*u(5) - 6*ze1*W*(u(4)-v(4)) + be1*(u(5)-v(5)) + al1*u(5) + ga1*term4;
end

% ==========================================================
function Res = hbm_op_secondary(u, v, q, W, W2, W_ze1_2, be1, be2, mu_mass, lam, ze1)
    Res = zeros(5,1);

    % DC
    Res(1) = be1*(u(1)-v(1)) + be2*u(1);

    mu_W2 = mu_mass*W2;
    lam_W = lam*W;

    % 1st harmonic
    Res(2) = -mu_W2*u(2) + W_ze1_2*(u(3)-v(3)) + be1*(u(2)-v(2)) + be2*u(2) - lam_W*q(3);
    Res(3) = -mu_W2*u(3) - W_ze1_2*(u(2)-v(2)) + be1*(u(3)-v(3)) + be2*u(3) + lam_W*q(2);

    % 3rd harmonic
    mu_W2_9 = 9*mu_W2;
    lam_W_3 = 3*lam_W;
    W_ze1_6 = 6*ze1*W;

    Res(4) = -mu_W2_9*u(4) + W_ze1_6*(u(5)-v(5)) + be1*(u(4)-v(4)) + be2*u(4) - lam_W_3*q(5);
    Res(5) = -mu_W2_9*u(5) - W_ze1_6*(u(4)-v(4)) + be1*(u(5)-v(5)) + be2*u(5) + lam_W_3*q(4);
end

% ==========================================================
function Res = hbm_op_circuit(u, xi2, W, W2, kap_e, kap_c, sigma)
% Circuit: kap_e Q'' + sigma Q' + kap_c Q = - xi2'
% -> kap_e Q'' + sigma Q' + kap_c Q + xi2' = 0

    Res = zeros(5,1);

    % DC
    Res(1) = kap_c*u(1);

    % 1st harmonic
    % Q' term becomes sigma*W*(...)
    Res(2) = -kap_e*W2*u(2) + sigma*W*u(3) + kap_c*u(2) + W*xi2(3);
    Res(3) = -kap_e*W2*u(3) - sigma*W*u(2) + kap_c*u(3) - W*xi2(2);

    % 3rd harmonic
    W3 = 3*W;
    W3_sq = 9*W2;

    Res(4) = -kap_e*W3_sq*u(4) + sigma*W3*u(5) + kap_c*u(4) + W3*xi2(5);
    Res(5) = -kap_e*W3_sq*u(5) - sigma*W3*u(4) + kap_c*u(5) - W3*xi2(4);
end
