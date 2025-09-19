% MATLAB code to simulate the HPV-Cervical Cancer model using RK4
% Varying m, n, k0, tau0 on C(t)
% Four subplots: each showing C(t) for low and high values of one parameter
% WITH WHITE BACKGROUND

clear all; close all; clc;

% Fixed Parameters (from Table 3)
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
gamma2 = 0.100000;  % Recovery from P

% Varying parameters' low and high values
m_low = 0.05;   m_high = 0.75;
n_low = 0.3;    n_high = 0.8;
k0_low = 0.0000001; k0_high = 0.99;
tau0_low = 0.2; tau0_high = 0.8;

% Baseline values for the others when varying one
m_base = 0.0100000;      % Original m
n_base = 0.350000;       % Original n
k0_base = 0.400000;      % Original k0
tau0_base = 0.350000;    % Original tau0

% Initial conditions
y0 = [200; 100; 100; 0; 56; 100];  % [S; I; P; C; T; R]

% Time span
tspan = 0:0.1:50;  % 0 to 50 years, step 0.1
h = 0.1;  % Step size for RK4

% Function handle for the model - now takes m, n, tau0, k0
model_func = @(t, y, m_val, n_val, tau0_val, k0_val) hpv_model(t, y, Lambda, mu, beta, alpha4, gamma3, gamma1, ...
                                      alpha2, delta, alpha3, theta, m_val, n_val, gamma2, tau0_val, k0_val);

% Solve for varying m (fix others to base)
[t_m_low, y_m_low] = rk4_solver(y0, tspan, h, model_func, m_low, n_base, tau0_base, k0_base);
C_m_low = y_m_low(:,4);

[t_m_high, y_m_high] = rk4_solver(y0, tspan, h, model_func, m_high, n_base, tau0_base, k0_base);
C_m_high = y_m_high(:,4);

% Solve for varying n (fix others to base)
[t_n_low, y_n_low] = rk4_solver(y0, tspan, h, model_func, m_base, n_low, tau0_base, k0_base);
C_n_low = y_n_low(:,4);

[t_n_high, y_n_high] = rk4_solver(y0, tspan, h, model_func, m_base, n_high, tau0_base, k0_base);
C_n_high = y_n_high(:,4);

% Solve for varying k0 (fix others to base)
[t_k0_low, y_k0_low] = rk4_solver(y0, tspan, h, model_func, m_base, n_base, tau0_base, k0_low);
C_k0_low = y_k0_low(:,4);

[t_k0_high, y_k0_high] = rk4_solver(y0, tspan, h, model_func, m_base, n_base, tau0_base, k0_high);
C_k0_high = y_k0_high(:,4);

% Solve for varying tau0 (fix others to base)
[t_tau0_low, y_tau0_low] = rk4_solver(y0, tspan, h, model_func, m_base, n_base, tau0_low, k0_base);
C_tau0_low = y_tau0_low(:,4);

[t_tau0_high, y_tau0_high] = rk4_solver(y0, tspan, h, model_func, m_base, n_base, tau0_high, k0_base);
C_tau0_high = y_tau0_high(:,4);

% Ensure same time vector
t = tspan;

% Create four-in-one figure WITH WHITE BACKGROUND
figure('Position', [100, 100, 1000, 800], ...
       'Color', 'white', ...           % Set figure background to white
       'InvertHardcopy', 'off');       % Ensure white background when printing

% Subplot 1: Impact of m on C(t)
subplot(2,2,1);
plot(t, C_m_low, 'b-', 'LineWidth', 2); hold on;
plot(t, C_m_high, 'r--', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('C (Cervical Cancer Cases)', 'FontSize', 10);
title('Impact of m on C(t)', 'FontSize', 12, 'FontWeight', 'bold');
legend('m = 0.05', 'm = 0.75', 'Location', 'best', 'FontSize', 9);
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 2: Impact of n on C(t)
subplot(2,2,2);
plot(t, C_n_low, 'b-', 'LineWidth', 2); hold on;
plot(t, C_n_high, 'r--', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('C (Cervical Cancer Cases)', 'FontSize', 10);
title('Impact of n on C(t)', 'FontSize', 12, 'FontWeight', 'bold');
legend('n = 0.3', 'n = 0.8', 'Location', 'best', 'FontSize', 9);
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 3: Impact of k0 on C(t)
subplot(2,2,3);
plot(t, C_k0_low, 'b-', 'LineWidth', 2); hold on;
plot(t, C_k0_high, 'r--', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('C (Cervical Cancer Cases)', 'FontSize', 10);
title('Impact of k_0 on C(t)', 'FontSize', 12, 'FontWeight', 'bold');
legend('k_0 = 0.0000001', 'k_0 = 0.99', 'Location', 'best', 'FontSize', 9);
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 4: Impact of tau0 on C(t)
subplot(2,2,4);
plot(t, C_tau0_low, 'b-', 'LineWidth', 2); hold on;
plot(t, C_tau0_high, 'r--', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('C (Cervical Cancer Cases)', 'FontSize', 10);
title('Impact of \tau_0 on C(t)', 'FontSize', 12, 'FontWeight', 'bold');
legend('\tau_0 = 0.2', '\tau_0 = 0.8', 'Location', 'best', 'FontSize', 9);
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Adjust layout for better spacing
sgtitle('Impact of Behavioral Parameters on Cervical Cancer Cases', ...
        'FontSize', 14, 'FontWeight', 'bold', 'Color', 'black');

% RK4 Solver Function - updated to pass m, n, tau0, k0
function [t_out, y_out] = rk4_solver(y0, tspan, h, func, m_val, n_val, tau0_val, k0_val)
    t_out = tspan(1):h:tspan(end);
    n_steps = length(t_out);
    y_out = zeros(n_steps, length(y0));
    y_out(1,:) = y0';
    t = t_out(1);
    
    for i = 1:n_steps-1
        k1 = func(t, y_out(i,:)', m_val, n_val, tau0_val, k0_val);
        k2 = func(t + h/2, y_out(i,:)' + (h/2)*k1, m_val, n_val, tau0_val, k0_val);
        k3 = func(t + h/2, y_out(i,:)' + (h/2)*k2, m_val, n_val, tau0_val, k0_val);
        k4 = func(t + h, y_out(i,:)' + h*k3, m_val, n_val, tau0_val, k0_val);
        
        y_out(i+1,:) = y_out(i,:) + (h/6)*(k1' + 2*k2' + 2*k3' + k4');
        t = t + h;
    end
end

% Model ODE Function - updated to take m, n, tau0, k0
function dydt = hpv_model(~, y, Lambda, mu, beta, alpha4, gamma3, gamma1, ...
                          alpha2, delta, alpha3, theta, m_val, n_val, gamma2, tau0_val, k0_val)
    S = y(1); I = y(2); P = y(3); C = y(4); T = y(5); R = y(6);
    N = S + I + P + C + T + R;
    
    if N == 0
        N = eps;  % Avoid division by zero
    end
    
    % Force of infection
    alpha1 = beta * alpha4 * (I + P + C) / N;
    
    % Awareness probability k(C)
    k = 1 / (1 + exp(-(k0_val + m_val * C)));
    
    % Screening rate tau(k)
    tau = min(1, tau0_val + n_val * k);
    
    % Derivatives
    dSdt = Lambda - alpha1*(1 - k)*S - gamma3*k*S - mu*S;
    dIdt = alpha1*(1 - k)*S - mu*I - gamma1*I - alpha2*I;
    dPdt = alpha2*I - theta*tau*P - mu*P - alpha3*P - gamma2*P;
    dCdt = alpha3*P - (mu + delta)*C;
    dTdt = theta*tau*P - mu*T;
    dRdt = gamma2*P - mu*R + gamma3*k*S + gamma1*I;
    
    dydt = [dSdt; dIdt; dPdt; dCdt; dTdt; dRdt];
end