% MATLAB code to simulate the HPV-Cervical Cancer model using RK4
% Plotting Total Population N, Awareness, and Screening vs time
% Three subplots in a 1x3 figure with white background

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

% Calculate total population N
N = S + I + P + C + T + R;

% Calculate awareness k(C) over time
k = 1 ./ (1 + exp(-(k0 + m * C)));

% Calculate screening rate tau(k) over time
tau = min(1, tau0 + n * k);

% Create three-in-one figure WITH WHITE BACKGROUND
figure('Position', [100, 100, 1200, 400], ...
       'Color', 'white', ...           % Set figure background to white
       'InvertHardcopy', 'off');       % Ensure white background when printing

% Subplot 1: Total Population N vs Time
subplot(1,3,1);
plot(t, N, 'b-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('N (Total Population)', 'FontSize', 10);
title('Total Population N(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 2: Awareness vs Time
subplot(1,3,2);
plot(t, k, 'g-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('k (Awareness)', 'FontSize', 10);
title('Awareness k(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Subplot 3: Screening vs Time
subplot(1,3,3);
plot(t, tau, 'r-', 'LineWidth', 2);
xlabel('Time (years)', 'FontSize', 10);
ylabel('\tau (Screening Rate)', 'FontSize', 10);
title('Screening Rate \tau(t)', 'FontSize', 12, 'FontWeight', 'bold');
grid on;
set(gca, 'Color', 'white');  % Set axes background to white

% Overall title
sgtitle('Population, Awareness, and Screening Dynamics Over Time', ...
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