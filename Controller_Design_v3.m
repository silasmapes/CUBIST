%% ===== 1-D System Design ===== %%

% =========================================================================
% Version 3 of the controller design for the one-dimensional version of the
% self balancing cube. This version converts the controller from continuous
% time to discrete time.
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
% _c        continuous-time
% d         (suffix) discrete-time (e.g. Ad, Bd)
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
% u_prev    torque held from previous step              [N*m]

% --- Sensors / Estimation ---
% a_t       accelerometer, tangential component         [m/s^2]
% a_r       accelerometer, radial component             [m/s^2]
% th_acc    tilt computed from accelerometer (raw)      [rad]
% gyro      gyro rate reading (incl. bias)              [rad/s]
% th_hat    tilt estimate (complementary filter)        [rad]
% alpha     discrete complementary filter weight        [-]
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
% phid_max  max design wheel speed (LQR weighting)      [rad/s]

% --- Discrete Time ---
% freq      controller sample rate                      [Hz]
% dt        sample period                               [s]
% t_end     simulation end time                         [s]
% n         number of simulation steps                  [-]
% k         time-step index                             [-]

% --- Linear Model / Control ---
% f         nonlinear dynamics, x_dot = f(x, u)
% f_nl      numeric function handle of f
% A, B      linearized state and input matrices (continuous)
% C, D      linearized output and feedthrough matrices (continuous)
% sys_c     continuous state-space system
% sys_d     discrete state-space system (ZOH)
% Ad, Bd    discrete state and input matrices
% Cd, Dd    discrete output and feedthrough matrices
% Adz, Bdz  discrete augmented (plant + filter) matrices
% K         discrete LQR gain, u = -K*x
% Kz        LQR gain arranged for augmented state z
% Q, R      LQR state and input weights
% ct, ob    controllability and observability matrices
% sat       torque saturation function
% fric      Coulomb friction function (simulation only)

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
p.thd_max = deg2rad(30);    % Max Design Tilt Rate [rad/s]
p.phid_max = 200;           % Max Design Wheel Speed [rad/s]

% Derived
p.mbar = p.m_b*p.l_b + p.m_w*p.l_w;
p.J = p.I_b + p.m_b*p.l_b^2 + p.m_w*p.l_w^2;



%% ----- Section 2: Equations of Motion ----- %%

syms th th_dot phi_dot tau_m real;

% State Vector
x = [th; th_dot; phi_dot];

% Net Torque on Wheel
tau_net = tau_m - p.b_visc*phi_dot;

% Dynamics Model
th_ddot = (p.mbar*p.g*sin(th) - tau_net)/p.J;
phi_ddot = tau_net/p.I_w - th_ddot;

% State-Space Model
f = [th_dot; th_ddot; phi_ddot];
f_nl = matlabFunction(f, 'Vars', {x, tau_m});



%% ----- Section 3: Linearization & Discretization ----- %%

% Dynamic & Control Matrices (Con.)
x_eq = [0; 0; 0];
u_eq = 0;
A = double(subs(jacobian(f,x), [x; tau_m], [x_eq; u_eq]));
B = double(subs(jacobian(f,tau_m), [x; tau_m], [x_eq; u_eq]));

% Continuous Controllability
cct = ctrb(A,B);
disp("Open-Loop Poles:")
disp(eig(A))
if rank(cct) == size(cct,2)
    disp("Con. Controllability: Yes")
else
    disp("Con. Controllability: No")
end

% Output Vector
a_t = p.g*sin(th) - p.l_imu*th_ddot;
a_r = p.g*cos(th) - p.l_imu*th_dot^2;
th_acc = atan2(a_t,a_r);
y = [th_acc; th_dot; phi_dot];

% Observability & Direct Matrices (Con.)
C = double(subs(jacobian(y,x), [x; tau_m], [x_eq; u_eq]));
D = double(subs(jacobian(y,tau_m), [x; tau_m], [x_eq; u_eq]));

% Continuous Observability
cob = obsv(A,C);
if rank(cob) == size(cob,2)
    disp("Con. Observability: Yes")
else
    disp("Con. Observability: No")
end

% Discrete-Time Frequency
freq = 1000;    % Sample Rate [Hz]
dt = 1/freq;    % Sample Period [s]

% Converts Model to Discrete-Time
sys_c = ss(A, B, C, D);
sys_d = c2d(sys_c, dt, 'zoh');
Ad = sys_d.A;
Bd = sys_d.B;
Cd = sys_d.C;
Dd = sys_d.D;

% Discrete Controllability & Observability
dct = ctrb(Ad,Bd);
if rank(dct) == size(dct,2)
    disp("Dis. Controllability: Yes")
else
    disp("Dis. Controllability: No")
end

dob = obsv(Ad,Cd);
if rank(dob) == size(dob,2)
    disp("Dis. Observability: Yes")
else
    disp("Dis. Observability: No")
end

%% ----- Section 4: LQR Design ----- %%

% Designs LQR controller in discrete time based on Bryson's Rule
Q = diag([1/p.th_max^2 1/p.thd_max^2 1/p.phid_max^2]);
R = 1/p.tau_max^2;
K = dlqr(Ad, Bd, Q, R);
disp("Dis. Closed-Loop Poles:")
disp(abs(eig(Ad - Bd*K)))



%% ----- Section 5: Simulation ----- %%

% Initial Conditions
x0 = [deg2rad(5); 0; 0];
th_hat0 = x0(1);
z0 = [x0; th_hat0];

% Discrete-Time Intervals
t_end = 10;
n = round(t_end/dt);

% Linear Simulation
[t_lin,z_lin,u_lin] = simLinear(n,dt,Ad,Bd,Cd,Dd,K,z0,p);

% Nonlinear Simulation
opts = odeset('RelTol',1e-6,'AbsTol',1e-8);
[t_nl,z_nl,u_nl] = simNonlinear(n,dt,K,z0,f_nl,p,opts);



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


Every
%% ----- Function: Linear Simulation ----- %%

% Motor saturation isn't currently included in linear model
function [t,z,u] = simLinear(n,dt,Ad,Bd,Cd,Dd,K,z0,p)
    % Adds Estimation to Dynamics and Control Matrices
    alpha = p.T_c/(p.T_c + dt);
    Adz = [Ad, zeros(3,1); dt*alpha*[0 1 0] + (1-alpha)*Cd(1,:), alpha];
    Bdz = [Bd; (1-alpha)*Dd(1)];
    bias = [0; 0; 0; alpha*dt*p.e_gy];

    if p.est
        Kz = [0, K(2), K(3), K(1)];
    else
        Kz = [K, 0];
    end

    disp("Dis. Closed-Loop Poles w/ Estimator:")
    disp(abs(eig(Adz - Bdz*Kz)));

    % Discrete-Time Simulation
    z = zeros(4,n+1);
    u = zeros(1,n+1);
    z(:,1) = z0;
    for k = 1:n
        u(k) = -Kz*z(:,k);
        z(:,k+1) = (Adz - Bdz*Kz)*z(:,k) + bias; 
    end
    u(n+1) = -Kz*z(:,n+1);

    z = z.';
    t = (0:n)*dt;
end



%% ----- Function: Nonlinear Simulation ----- %%

function [t,z,u] = simNonlinear(n,dt,K,z0,f_nl,p,opts)
    sat = @(u) min(max(u, -p.tau_max), p.tau_max);
    fric = @(x) p.tau_coul*tanh(x(3)/p.w_eps);
    alpha = p.T_c/(p.T_c + dt);

    z = zeros(4,n+1);
    u = zeros(1,n+1);
    
    z(:,1) = z0;
    x = z0(1:3);
    th_hat = z0(4);
    u_prev = 0;
    
    % Loop Process
    % 1. Sense state with previous input
    % 2. Estimate state with sensor error
    % 3. Control current input
    % 4. Propagate to next state
    for k = 1:n
        % 1. Sensor
        xd = f_nl(x, u_prev - fric(x));
        a_t = p.g*sin(x(1)) - p.l_imu*xd(2);
        a_r = p.g*cos(x(1)) - p.l_imu*x(2)^2;
        th_acc = atan2(a_t,a_r);
        gyro = x(2) + p.e_gy;

        % 2. Estimation
        th_hat = alpha*(th_hat + gyro*dt) + (1-alpha)*th_acc;

        % 3. Control
        u(k) = controller([x; th_hat], K, p, sat);

        % 4. Propagate
        [~,X] = ode45(@(t,xx) f_nl(xx, u(k) - fric(xx)), [0 dt], x, opts);
        x = X(end,:)';

        z(:,k+1) = [x; th_hat];
        u_prev = u(k);
    end

    u(n+1) = u(n);
    z = z.';
    t = (0:n)*dt;
end

function u = controller(z,K,p,sat)
    if p.est
        x_ctrl = [z(4); z(2); z(3)];
    else
        x_ctrl = z(1:3);
    end

    u = sat(-K*x_ctrl);
end