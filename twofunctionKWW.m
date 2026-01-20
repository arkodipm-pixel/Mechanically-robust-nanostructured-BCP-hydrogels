% === Double-KWW Fit without Smoothing, with Uniform Log-Time Sampling ===
clear; clc; close all;

%% === Load Normalized Stress Relaxation Data ===
data = readmatrix('file.csv');  % [time (s), normalized stress]
t_raw = data(:,1);
sigma_raw = data(:,2);  % Already normalized

%% === Interpolate Raw Curve on Uniform Log-Time Grid ===
n_points = 100000;  % number of log-spaced points for fitting
t_log_uniform = logspace(log10(min(t_raw)), log10(max(t_raw)), n_points)';
sigma_interp = interp1(t_raw, sigma_raw, t_log_uniform, 'pchip');

%% === Double-KWW Model ===
double_kww_model = @(p, t) p(1)*exp(-(t./p(2)).^p(3)) + ...
                           p(4)*exp(-(t./p(5)).^p(6)) + ...
                           (1 - p(1) - p(4));  % Ginf = 1 - G1 - G2

% Initial parameters: [G1, tau1, beta1, G2, tau2, beta2]
p0 = [0.4, 1, 0.5, 0.4, 100, 0.5];
lb = [0, 1e-3, 0.1, 0, 1e-3, 0.1];
ub = [1, 1e4, 1, 1, 1e4, 1];

% === Fit Using Nonlinear Least Squares ===
options = optimoptions('lsqcurvefit', 'Display', 'iter', 'MaxFunctionEvaluations', 5e4);
p_fit = lsqcurvefit(double_kww_model, p0, t_log_uniform, sigma_interp, lb, ub, options);

% Extract fitted parameters
G1    = p_fit(1);
tau1  = p_fit(2);
beta1 = p_fit(3);
G2    = p_fit(4);
tau2  = p_fit(5);
beta2 = p_fit(6);
Ginf  = 1 - G1 - G2;

% Compute fitted curve on log grid
sigma_fit_log = double_kww_model(p_fit, t_log_uniform);

% Interpolate fitted curve back to raw time points
sigma_fit_interp = interp1(t_log_uniform, sigma_fit_log, t_raw, 'pchip');

%% === Plot Result ===
figure;
semilogx(t_raw, sigma_raw, 'ko', 'DisplayName', 'Raw Data'); hold on;
semilogx(t_raw, sigma_fit_interp, 'r-', 'LineWidth', 2, 'DisplayName', 'Double-KWW Fit');
xlabel('Time (s)'); ylabel('Normalized Stress');
title(sprintf('Double-KWW Fit: G1=%.2f, τ1=%.2g, β1=%.2f | G2=%.2f, τ2=%.2g, β2=%.2f | G∞=%.2f', ...
    G1, tau1, beta1, G2, tau2, beta2, Ginf));
legend show; grid on;

%% === Print Fitted Parameters ===
fprintf('\n--- Fitted Parameters: Double-KWW Model ---\n');
fprintf('G1     = %.4f\n', G1);
fprintf('tau1   = %.4f s\n', tau1);
fprintf('beta1  = %.4f\n', beta1);
fprintf('G2     = %.4f\n', G2);
fprintf('tau2   = %.4f s\n', tau2);
fprintf('beta2  = %.4f\n', beta2);
fprintf('Ginf   = %.4f\n', Ginf);

%% === Export Raw + Fitted Stress ===
export_matrix = [t_raw, sigma_raw, sigma_fit_interp];
header = {'t_raw', 'sigma_raw', 'sigma_fit'};
filename = 'export_file.csv';

fid = fopen(filename, 'w');
fprintf(fid, '%s,%s,%s\n', header{:});
fclose(fid);
dlmwrite(filename, export_matrix, '-append');

fprintf('Exported raw data + fitted stress to "%s"\n', filename);