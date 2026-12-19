%% ===== 1-D System Design ===== %%

% =========================================================================
% Version 2 of the controller design for the one-dimensional version of the
% self balancing cube. This version adds estimation from an imu through the
% use of a complimantary filter. Code organization and descriptions are
% improved and a nomenclature is added.
% =========================================================================

clc; clear; close all

%% ----- Section 0: Nomenclature ----- %%

% --- Subscripts / Suffixes ---
% _b        body (frame) variables
% _w        wheel variables
% _dot      first time derivative
% _ddot     second time derivative
% _hat      estimated value
% _acc      value derived from accelerometer
% _eq       equilibrium (linearization) value
% _max      design or hardware limit
% 0         initial value (e.g. x0)
% _lin      linear simulation result
% _nl       nonlinear model / simulation result
% z         (prefix/suffix) augmented system, incl. estimator

% --- States ---
% th        body tilt from upright                      [rad]
% th_dot    body tilt rate                              [rad/s]
% th_ddot   body angular acceleration                   [rad/s^2]
% phi       wheel angle relative to body                [rad]
% phi_dot   wheel speed relative to body                [rad/s]
% phi_ddot  wheel angular accel. relative to body       [rad/s^2]
% x         state vector [th; th_dot; phi_dot]
% z         augmented state [th; th_dot; phi_dot; th_hat]

% --- Torques / Inputs ---
% tau_m     commanded motor torque (control input u)    [N*m]
% tau_net   net torque on wheel (motor - friction)      [N*m]
% u         control input (= tau_m)                     [N*m]

% --- Sensors / Estimation ---
% a_t       accelerometer, tangential component         [m/s^2]
% a_r       accelerometer, radial component             [m/s^2]
% th_acc    tilt computed from accelerometer (raw)      [rad]
% th_hat    tilt estimate (complementary filter)        [rad]
% y         output vector [th_acc; th_dot; phi_dot]

% --- Parameters (p.) ---
% g         gravitational acceleration                  [m/s^2]
% m_b, m_w  body / wheel mass                           [kg]
% l_b, l_w  pivot to body COM / wheel center distance   [m]
% I_b       body inertia about its own COM              [kg*m^2]
% I_w       wheel inertia about spin axis               [kg*m^2]
% mbar      gravity moment coeff. (m_b*l_b + m_w*l_w)   [kg*m]
% J         inertia about pivot, excl. wheel spin       [kg*m^2]
% b_visc    wheel viscous friction coefficient          [N*m*s/rad]
% tau_coul  wheel Coulomb friction magnitude            [N*m]
% w_eps     Coulomb tanh() smoothing width              [rad/s]
% l_imu     pivot to IMU distance                       [m]
% e_gy      gyro bias                                   [rad/s]
% est       true = controller uses th_hat               [-]
% T_c       complementary filter time constant          [s]
% tau_max   motor torque limit                          [N*m]
% th_max    max design tilt (LQR weighting)             [rad]
% thd_max   max design tilt rate (LQR weighting)        [rad/s]
% psid_max  max design wheel speed (LQR weighting)      [rad/s]

% --- Linear Model / Control ---
% f         nonlinear dynamics, x_dot = f(x, u)
% f_nl      numeric function handle of f
% A, B      linearized state and input matrices
% C, D      linearized output and feedthrough matrices
% Az, Bz    augmented (plant + filter) matrices
% Kz        LQR gain arranged for augmented state z
% K         LQR state-feedback gain, u = -K*x
% Q, R      LQR state and input weights
% ct, ob    controllability and observability matrices
% sat       torque saturation function

%% ----- Section 1: Properties ----- %%

p = struct();

p.g = 9.81;

% Frame
p.m_b = 0.05;          % Mass [kg]
p.l_b = 0.03;          % Pivot to CoM [m]
p.I_b = 1.67e-4;       % Inertia [kg*m^2]

% Wheel
p.m_w = 0.1;           % Mass [kg]
p.l_w = 0.05;          % Pivot to Wheel Mount [m]
p.I_w = 8.1e-4;        % Inertia [kg*m^2]

% Actuator
p.b_visc = 0.01;        % Viscous Coefficient [N*m*s/rad]
p.tau_coul = 0.01;      % Coulomb Friction Magnitude (Simulation Only) [N*m]
p.w_eps = 0.5;          % Smoothing width for Coulomb sign() [rad/s]

% IMU
p.l_imu = 0.03;          % Pivot to Sensor [m]
p.e_gy = deg2rad(0.5);   % Gyro bias [rad/s]

% Complementary Filter
p.est = true;          % Uses Estimated Theta
p.T_c = 0.5;           % Filter Time Constant [s]

% Maximum Values
p.tau_max = 0.1;            % Motor Torque Limit [N*m]
p.th_max = deg2rad(2);      % Max Design Tilt [rad]
p.th_dot_max = deg2rad(30);    % Max Design Tilt Rate [rad/s]
p.phi_dot_max = 200;           % Max Design Wheel Speed [rad/s]

% Derived
p.mbar = p.m_b*p.l_b + p.m_w*p.l_w;
p.J = p.I_b + p.m_b*p.l_b^2 + p.m_w*p.l_w^2;

%% ----- Section 2: Equations of Motion ----- %%

syms th th_dot phi_dot tau_m real;

x = [th; th_dot; phi_dot];

% Torques
tau_net = tau_m - p.b_visc*phi_dot;

% Angular Acceleration
th_ddot = (p.mbar*p.g*sin(th) - tau_net)/p.J;
phi_ddot = tau_net/p.I_w - th_ddot;

% Non-Linear Dynamics
f = [th_dot; th_ddot; phi_ddot];
f_nl = matlabFunction(f, 'Vars', {x, tau_m});

%% ----- Section 3: Linearization, Controllability & Observability----- %%

x_eq = [0; 0; 0];
u_eq = 0;

A = double(subs(jacobian(f,x), [x; tau_m], [x_eq; u_eq]));
B = double(subs(jacobian(f,tau_m), [x; tau_m], [x_eq; u_eq]));

ct = ctrb(A,B);

disp("Open-Loop Poles:")
disp(eig(A))
if rank(ct) == size(ct,2)
    disp("Controllability: Yes")
else
    disp("Controllability: No")
end

a_t = p.g*sin(th) - p.l_imu*th_ddot;
a_r = p.g*cos(th) - p.l_imu*th_dot^2;
th_acc = atan2(a_t,a_r);
y = [th_acc; th_dot; phi_dot];

C = double(subs(jacobian(y,x), [x; tau_m], [x_eq; u_eq]));
D = double(subs(jacobian(y,tau_m), [x; tau_m], [x_eq; u_eq]));

ob = obsv(A,C);

if rank(ob) == size(ob,2)
    disp("Observability: Yes")
else
    disp("Observability: No")
end

%% ----- Section 4: LQR Design ----- %%

Q = diag([1/p.th_max^2 1/p.th_dot_max^2 1/p.phi_dot_max^2]);
R = 1/p.tau_max^2;
K = lqr(A, B, Q, R);
disp("Closed-Loop Poles:")
disp(eig(A - B*K))

%% ----- Section 5: Simulation ----- %%

x0 = [deg2rad(5); 0; 0];
th_hat0 = x0(1);
z0 = [x0; th_hat0];
tspan = [0 10];
opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

% Linear Simulation
[t_lin,z_lin,u_lin] = simLinear(tspan,A,B,C,D,K,z0,p,opts);

% Nonlinear Simulation
[t_nl,z_nl,u_nl] = simNonlinear(tspan,K,z0,f_nl,p,opts);



%% ----- Section 6: Plots ----- %%

figure('Name', '1-D Cube LQR + Complementary Filter');
tiledlayout(5, 1, 'TileSpacing', 'compact');

nexttile
plot(t_lin, rad2deg(z_lin(:,1)), t_nl, rad2deg(z_nl(:,1)), '--', t_nl, rad2deg(z_nl(:,4)), ':'); grid on
ylabel('\theta [deg]'); legend('Linear', 'Nonlinear', 'Nonlinear \theta_{hat}', 'Location', 'best')

nexttile
plot(t_lin, rad2deg(z_lin(:,4) - z_lin(:,1)), t_nl, rad2deg(z_nl(:,4) - z_nl(:,1)), '--'); grid on
ylabel('Est. error [deg]')

nexttile
plot(t_lin, rad2deg(z_lin(:,2)), t_nl, rad2deg(z_nl(:,2)), '--'); grid on
ylabel('\theta dot [deg/s]')

nexttile
plot(t_lin, z_lin(:,3)*60/(2*pi), t_nl, z_nl(:,3)*60/(2*pi), '--'); grid on
ylabel('\phi dot [rpm]')

nexttile
plot(t_lin, u_lin, t_nl, u_nl, '--'); grid on
ylabel('\tau_m [N m]'); xlabel('Time [s]')

%% ----- Function: Linear Simultion ----- %%

function [t_lin,z_lin,u_lin] = simLinear(tspan,A,B,C,D,K,z0,p,opts)
    Az = [A, zeros(3,1); [0 1 0] + C(1,:)/p.T_c, -1/p.T_c];
    Bz = [B; D(1)/p.T_c];

    if p.est
        Kz = [0, K(2), K(3), K(1)];
    else
        Kz = [K, 0];
    end

    disp("Closed-Loop Poles w/ Estimator:")
    disp(eig(Az - Bz*Kz));

    [t_lin,z_lin] = ode45(@(tspan, z)(Az - Bz*Kz)*z + [0; 0; 0; p.e_gy], tspan, z0, opts);
    u_lin = -(Kz*z_lin')';
end

%% ----- Function: Nonlinear Simulation ----- %%

function [t_nl,z_nl,u_nl] = simNonlinear(tspan,K,z0,f_nl,p,opts)
    sat = @(u) min(max(u, -p.tau_max), p.tau_max);

    [t_nl,z_nl] = ode45(@(tspan,z) closedLoop(z,K,f_nl,p,sat), tspan, z0, opts);

    u_nl = zeros(numel(t_nl),1);
    for i = 1:numel(t_nl)
        u_nl(i) = controller(z_nl(i,:)',K,p,sat);
    end
end

function zdot = closedLoop(z,K,f_nl,p,sat)
    x = z(1:3);
    th_hat = z(4);

    u = controller(z,K,p,sat);

    xdot = f_nl(x, u - p.tau_coul*tanh(x(3)/p.w_eps));

    a_t = p.g*sin(x(1)) - p.l_imu*xdot(2);
    a_r = p.g*cos(x(1)) - p.l_imu*x(2)^2;
    th_acc = atan2(a_t,a_r);
    thd_hat = x(2) + p.e_gy + (th_acc - th_hat)/p.T_c;

    zdot = [xdot; thd_hat];

end

function u = controller(z,K,p,sat)
    if p.est
        x_ctrl = [z(4); z(2); z(3)];
    else
        x_ctrl = z(1:3);
    end

    u = sat(-K*x_ctrl);
end