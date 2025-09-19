% MATLAB code to simulate the HPV-Cervical Cancer model using RK4
% Plotting all six population classes (S, I, P, C, T, R) over time
% Six subplots in a 3x2 figure with white background

clear all; close all; clc;

% Parameters (from Table 3)
Lambda = 9.016228;  % Recruitment rate
mu = 0.016200;      % Natural death rate
beta = 0.556000;    % Transmission rate
alpha4 = 1.250000;  % Rate of acquiring new partners
gamma3 = 0.125000;  % Vaccination rate
gamma1 = 0.990000;  % Recovery rate from I
alpha2 = 0.100000;  % Rate from I to P
delta = 0.010000;   % Cancer mortality
alpha3 = 0.080000;  % Rate from P to C
theta = 0.030000;   % Movement rate to T
m = 0.0100000;      % Awareness sensitivity
n = 0.350000;       % Screening sensitivity
gamma2 = 0.100000;  % Recovery from P
tau0 = 0.350000;    % Baseline screening rate
k0 = 0.400000;      % Baseline awareness parameter

% Initial conditions
y0 = [200; 100; 100; 0; 56; 100];  % [S; I; P; C; T; R]

% Time span
tspan = 0:0.1:50;  % 0 to 50 years, step 0.1
h = 0.1;  % Step size for RK4

% Function handle for the model
model_func = @(t, y) hpv_model(t, y, Lambda, mu, beta, alpha4, gamma3, gamma1, ...
                              alpha2, delta, alpha3, theta, m, n, gamma2, tau0, k0);

% Solve using RK4
[t_out, y_out] = rk4_solver(y0, tspan, h, model_func);

% Extract state variables
S = y_out(:,1);
I = y_out(:,2);
P = y_out(:,3);
C = y_out(:,4);
T = y_out(:,5);
R = y_out(:,6);
t = t_out;

% Create six-in-one figure WITH WHITE BACKGROUND
figure('Position', [100, 100, 1200, 800], ...
       'Color', 'white', ...           % Set figure background to white
       'InvertHardcopy', 'off');       % Ensure white background when printing

% Subplot 1: Susceptible (S)
subplot(3,2,1);
plot(t, S, 'b-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('S (Susceptible)', 'FontSize', 10);
title('Susceptible Population S(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 2: Infected (I)
subplot(3,2,2);
plot(t, I, 'r-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('I (Infected)', 'FontSize', 10);
title('Infected Population I(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 3: Precancerous (P)
subplot(3,2,3);
plot(t, P, 'g-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('P (Precancerous)', 'FontSize', 10);
title('Precancerous Lesions P(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 4: Cervical Cancer (C)
subplot(3,2,4);
plot(t, C, 'm-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('C (Cancer Cases)', 'FontSize', 10);
title('Cervical Cancer Cases C(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 5: Treated (T)
subplot(3,2,5);
plot(t, T, 'c-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('T (Treated)', 'FontSize', 10);
title('Treated Cases T(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 6: Removed/Recovered (R)
subplot(3,2,6);
plot(t, R, 'k-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('R (Removed/Recovered)', 'FontSize', 10);
title('Removed/Recovered R(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Overall title
sgtitle('Dynamics of All Population Classes Over Time', ...
        'FontSize', 14, 'FontWeight', 'bold', 'Color', 'black');

% RK4 Solver Function
function [t_out, y_out] = rk4_solver(y0, tspan, h, func)
    t_out = tspan(1):h:tspan(end);
    n_steps = length(t_out);
    y_out = zeros(n_steps, length(y0));
    y_out(1,:) = y0';
    t = t_out(1);
    
    for i = 1:n_steps-1
        k1 = func(t, y_out(i,:)');
        k2 = func(t + h/2, y_out(i,:)' + (h/2)*k1);
        k3 = func(t + h/2, y_out(i,:)' + (h/2)*k2);
        k4 = func(t + h, y_out(i,:)' + h*k3);
        
        y_out(i+1,:) = y_out(i,:) + (h/6)*(k1' + 2*k2' + 2*k3' + k4');
        t = t + h;
    end
end

% Model ODE Function
function dydt = hpv_model(~, y, Lambda, mu, beta, alpha4, gamma3, gamma1, ...
                          alpha2, delta, alpha3, theta, m, n, gamma2, tau0, k0)
    S = y(1); I = y(2); P = y(3); C = y(4); T = y(5); R = y(6);
    N = S + I + P + C + T + R;
    
    if N == 0
        N = eps;  % Avoid division by zero
    end
    
    % Force of infection
    alpha1 = beta * alpha4 * (I + P + C) / N;
    
    % Awareness probability k(C)
    k = 1 / (1 + exp(-(k0 + m * C)));
    
    % Screening rate tau(k)
    tau = min(1, tau0 + n * k);
    
    % Derivatives
    dSdt = Lambda - alpha1*(1 - k)*S - gamma3*k*S - mu*S;
    dIdt = alpha1*(1 - k)*S - mu*I - gamma1*I - alpha2*I;
    dPdt = alpha2*I - theta*tau*P - mu*P - alpha3*P - gamma2*P;
    dCdt = alpha3*P - (mu + delta)*C;
    dTdt = theta*tau*P - mu*T;
    dRdt = gamma2*P - mu*R + gamma3*k*S + gamma1*I;
    
    dydt = [dSdt; dIdt; dPdt; dCdt; dTdt; dRdt];
end