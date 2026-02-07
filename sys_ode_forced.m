function dydt = sys_ode_forced(t, y, sysP, Omega, Fw)
%SYS_ODE_FORCED  Forced 2DOF electromechanical nonlinear system in nondim time tau
% State y = [x1; x1d; x2; x2d; q; qd]
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c]
%
% Equations consistent with your nondimensional model:
% x1'' + 2ze1(x1'-x2') + be1(x1-x2) + al1*x1 + ga1*x1^3 = Fw*cos(Omega*t)
% mu*x2'' + 2ze1(x2'-x1') + be1(x2-x1) + be2*x2 = lam*qd
% kap_e*q'' + q' + kap_c*q = -x2'

    be1   = sysP(1);
    be2   = sysP(2);
    mu    = sysP(3);
    al1   = sysP(4);
    ga1   = sysP(5);
    ze1   = sysP(6);
    lam   = sysP(7);
    kap_e = sysP(8);
    kap_c = sysP(9);

    if kap_e <= 0
        error('kap_e must be > 0 for the electrical second-order ODE.');
    end
    if mu <= 0
        error('mu must be > 0.');
    end

    x1  = y(1);  x1d = y(2);
    x2  = y(3);  x2d = y(4);
    q   = y(5);  qd  = y(6);

    dydt = zeros(6,1);

    % x1
    dydt(1) = x1d;
    dydt(2) = Fw*cos(Omega*t) ...
              - ( 2*ze1*(x1d-x2d) + be1*(x1-x2) + al1*x1 + ga1*x1^3 );

    % x2
    dydt(3) = x2d;
    mech_terms = 2*ze1*(x2d-x1d) + be1*(x2-x1) + be2*x2;
    dydt(4) = ( -mech_terms + lam*qd )/mu;

    % q
    dydt(5) = qd;
    dydt(6) = ( -x2d - qd - kap_c*q )/kap_e;
end
