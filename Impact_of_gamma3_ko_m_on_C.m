% MATLAB code to simulate the HPV-Cervical Cancer model using RK4
% Impact of gamma3, k0, and m on Infectious I compartment
% Three subplots labeled as (a), (b), (c) with white background
% Two values for each parameter

clear all; close all; clc;

% Fixed Parameters (from Table 3)
Lambda = 9.016228;  % Recruitment rate
mu = 0.016200;      % Natural death rate
beta = 0.556000;    % Transmission rate
alpha4 = 1.250000;  % Rate of acquiring new partners
gamma1 = 0.990000;  % Recovery rate from I
alpha2 = 0.100000;  % Rate from I to P
delta = 0.010000;   % Cancer mortality
alpha3 = 0.080000;  % Rate from P to C
theta = 0.030000;   % Movement rate to T
n = 0.350000;       % Screening sensitivity
gamma2 = 0.100000;  % Recovery from P
tau0 = 0.350000;    % Baseline screening rate

% Varying parameters' low and high values
gamma3_low = 0.05;  gamma3_high = 0.2;    % Around baseline 0.125
k0_low = 0.0000001; k0_high = 0.9;        % Around baseline 0.4
m_low = 0.005;      m_high = 0.02;        % Around baseline 0.01

% Baseline values for others
gamma3_base = 0.125000;
k0_base = 0.400000;
m_base = 0.0100000;

% Initial conditions
y0 = [200; 100; 100; 0; 56; 100];  % [S; I; P; C; T; R]

% Time span
tspan = 0:0.1:50;  % 0 to 50 years, step 0.1
h = 0.1;  % Step size for RK4

% Function handle for the model - takes gamma3, k0, m
model_func = @(t, y, gamma3_val, k0_val, m_val) hpv_model(t, y, Lambda, mu, beta, alpha4, gamma3_val, gamma1, ...
                                      alpha2, delta, alpha3, theta, m_val, n, gamma2, tau0, k0_val);

% Solve for varying gamma3 (fix k0 and m to base)
[t_g3_low, y_g3_low] = rk4_solver(y0, tspan, h, model_func, gamma3_low, k0_base, m_base);
I_g3_low = y_g3_low(:,2);

[t_g3_high, y_g3_high] = rk4_solver(y0, tspan, h, model_func, gamma3_high, k0_base, m_base);
I_g3_high = y_g3_high(:,2);

% Solve for varying k0 (fix gamma3 and m to base)
[t_k0_low, y_k0_low] = rk4_solver(y0, tspan, h, model_func, gamma3_base, k0_low, m_base);
I_k0_low = y_k0_low(:,2);

[t_k0_high, y_k0_high] = rk4_solver(y0, tspan, h, model_func, gamma3_base, k0_high, m_base);
I_k0_high = y_k0_high(:,2);

% Solve for varying m (fix gamma3 and k0 to base)
[t_m_low, y_m_low] = rk4_solver(y0, tspan, h, model_func, gamma3_base, k0_base, m_low);
I_m_low = y_m_low(:,2);

[t_m_high, y_m_high] = rk4_solver(y0, tspan, h, model_func, gamma3_base, k0_base, m_high);
I_m_high = y_m_high(:,2);

% Ensure same time vector
t = tspan;

% Create three-in-one figure WITH WHITE BACKGROUND
figure('Position', [100, 100, 800, 900], ...
       'Color', 'white', ...           % Set figure background to white
       'InvertHardcopy', 'off');       % Ensure white background when printing

% Subplot 1: Impact of gamma3 on I(t) - labeled as (a)
subplot(3,1,1);
plot(t, I_g3_low, 'b-', 'LineWidth', 2); hold on;
plot(t, I_g3_high, 'r--', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('I (Infected)', 'FontSize', 10);
title('(a) Impact of \gamma_3 on I(t)', 'FontSize', 12, 'FontWeight', 'bold');
legend('\gamma_3 = 0.05', '\gamma_3 = 0.2', 'Location', 'best', 'FontSize', 9);
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 2: Impact of k0 on I(t) - labeled as (b)
subplot(3,1,2);
plot(t, I_k0_low, 'b-', 'LineWidth', 2); hold on;
plot(t, I_k0_high, 'r--', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('I (Infected)', 'FontSize', 10);
title('(b) Impact of k_0 on I(t)', 'FontSize', 12, 'FontWeight', 'bold');
legend('k_0 = 0.0000001', 'k_0 = 0.9', 'Location', 'best', 'FontSize', 9);
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 3: Impact of m on I(t) - labeled as (c)
subplot(3,1,3);
plot(t, I_m_low, 'b-', 'LineWidth', 2); hold on;
plot(t, I_m_high, 'r--', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('I (Infected)', 'FontSize', 10);
title('(c) Impact of m on I(t)', 'FontSize', 12, 'FontWeight', 'bold');
legend('m = 0.0001', 'm = 0.02', 'Location', 'best', 'FontSize', 9);
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Overall title
sgtitle('Impact of Control and Awareness Parameters on Infectious Compartment', ...
        'FontSize', 14, 'FontWeight', 'bold', 'Color', 'black');

% RK4 Solver Function - updated to pass gamma3, k0, m
function [t_out, y_out] = rk4_solver(y0, tspan, h, func, gamma3_val, k0_val, m_val)
    t_out = tspan(1):h:tspan(end);
    n_steps = length(t_out);
    y_out = zeros(n_steps, length(y0));
    y_out(1,:) = y0';
    t = t_out(1);
    
    for i = 1:n_steps-1
        k1 = func(t, y_out(i,:)', gamma3_val, k0_val, m_val);
        k2 = func(t + h/2, y_out(i,:)' + (h/2)*k1, gamma3_val, k0_val, m_val);
        k3 = func(t + h/2, y_out(i,:)' + (h/2)*k2, gamma3_val, k0_val, m_val);
        k4 = func(t + h, y_out(i,:)' + h*k3, gamma3_val, k0_val, m_val);
        
        y_out(i+1,:) = y_out(i,:) + (h/6)*(k1' + 2*k2' + 2*k3' + k4');
        t = t + h;
    end
end

% Model ODE Function - updated to take gamma3, k0, m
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