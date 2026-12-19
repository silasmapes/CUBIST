%% ===== 1-D System Design ===== %%

clc; clear; close all

g = 9.81;

%% ----- Section 1: Mass Properties ----- %%

p = struct();

% Frame
p.m_f = 0.05;         % Mass [kg]
p.r_f = 0.03;         % Parallel-Axis Radius [m]
p.I_f = 1.67e-4;      % Inertia [kg*m^2]

% Wheel
p.m_w = 0.1;         % Mass [kg]
p.r_w = 0.05;        % Parallel-Axis Radius [m]
p.I_w = 8.1e-4;      % Inertia [kg*m^2]

% Actuator
p.k = 0.01;            % Viscous Coefficient [N*m*s/rad]
p.tau_c = 0.01;        % Coulomb Friction Magnitude (Simulation Only) [N*m]
p.w_eps = 0.5;         % Smoothing width for Coulomb sign() [rad/s]
p.tau_max = 0.1;       % Motor Torque Limit [N*m]

% Derived
p.mbar = p.m_f*p.r_f + p.m_w*p.r_w;
p.J = p.I_f + p.m_f*p.r_f^2 + p.m_w*p.r_w^2;

%% ----- Section 2: Equations of Motion ----- %%

syms theta theta_dot psi_dot tau_v real;
x = [theta; theta_dot; psi_dot];

% Work
tau = tau_v - p.k*psi_dot;

% Angular Acceleration
theta_2dot = (p.mbar*g*sin(theta) - tau)/p.J;
psi_2dot = tau/p.I_w - theta_2dot;

% Non-Linear Dynamics
f = [theta_dot; theta_2dot; psi_2dot];
f_nl = matlabFunction(f, 'Vars', {x, tau_v});

%% ----- Section 3: Linearization & Controllability ----- %%

x_eq = [0; 0; 0];
u_eq = 0;

A = double(subs(jacobian(f,x), [x; tau_v], [x_eq; u_eq]));
B = double(subs(jacobian(f,tau_v), [x; tau_v], [x_eq; u_eq]));

c = ctrb(A,B);

disp("Open-Loop Poles:")
disp(eig(A))
if rank(c) == size(c,2)
    disp("Controllability: Yes")
else
    disp("Controllability: No")
end

%% ----- Section 4: LQR Design ----- %%

Q = diag([10 100 1]);
R = 0.01;
K = lqr(A, B, Q, R);
disp("Closed-Loop Poles:")
disp(eig(A - B*K))

%% ----- Section 5: Simulation ----- %%

x0 = [deg2rad(5); 0; 0];
t = [0 10];
opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

sat = @(u) min(max(u, -p.tau_max), p.tau_max);
u_ctrl = @(x) sat(-K*x);

% Linear closed loop
[Tl,Xl] = ode45(@(t, x)(A - B*K)*x, t, x0, odeset);

% Nonlinear open loop
f_sim = @(t, x) f_nl(x, u_ctrl(x) - p.tau_c*tanh(x(3)/p.w_eps));
[Tn,Xn] = ode45(f_sim, t, x0, opts);

Un = arrayfun(@(i) u_ctrl(Xn(i, :)'), 1:numel(Tn));

%% ----- Section 6: Plots ----- %%
figure('Name', '1-D Cube LQR');
tiledlayout(4, 1, 'TileSpacing', 'compact');

nexttile
plot(Tl, rad2deg(Xl(:, 1)), Tn, rad2deg(Xn(:, 1)), '--'); grid on
ylabel('\theta [deg]'); legend('Linear', 'Nonlinear', 'Location', 'best')

nexttile
plot(Tl, rad2deg(Xl(:, 2)), Tn, rad2deg(Xn(:, 2)), '--'); grid on
ylabel('\theta dot [deg/s]')

nexttile
plot(Tl, Xl(:, 3)*60/(2*pi), Tn, Xn(:, 3)*60/(2*pi), '--'); grid on
ylabel('\psi dot [rpm]')

nexttile
plot(Tn, Un); grid on
ylabel('\tau_v [N m]'); xlabel('Time [s]')