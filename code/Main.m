clc; clear; close all;
% Parameters
r_c = [0,0,0]'; % the center of the CAPA (centered at the origin)
f = 2.4e9; % Frequency (Hz)
lambda = 3e8 / f; % Wavelength (m)
At = 0.25; % the CAPA Area (m^2)
Lx = sqrt(At); % Length of CAPA along x-axis (m)
Ly = sqrt(At); % Length of CAPA along y-axis (m)
L = [Lx, Ly, 0];
K = 10; % Number of legitmate users
W = 3; % Number of Eavesdropper
eta = 120*pi; % Intrinsic impedance of free space
uk = [0 1 0]'; % User Polarization Direction
uy = [0 1 0]'; % CAPA Polarization Direction
Ux = 5; % Range of the location of users along x-axis (-5m to 5m)
Uy = 5; % Range of the location of users along y-axis (-5m to 5m)
Uz_min = 15; % Minimum location along z-axis
Uz_max = 30; % Maximum location along z-axis
P_T = 0.1; % Transmit-power budget (A^2)
sigma = 5.6e-3; % The noise power 5.6 * 10^-3 V^2/m^2
alpha_k = ones(K,1);
M = 20; % The number of samples of the Gauss-Legendre quadrature
Realizations_num = 500;
epsilon = 1e-3;
kappa = 1; % Rician Factor
ch = 2; % Considering the Fourier-based channels
%% Generate fully random legitimate-user and eavesdropper locations
r = [-Ux + (Ux - (-Ux)) * rand(2, K+W); Uz_min + (Uz_max - Uz_min) * rand(1, K+W)]; % Users locations
% load("users.mat");

sigma_k = sigma * ones(K+W,1); % Noise variance vector

%% Solutions

[H, F_H, H_S] = Correlation_Matrix_Rician_mp(Lx, Ly, M, K+W, uk, uy, r, eta, lambda, sigma_k, kappa, ch);

[X_GMSR, A_GMSR, B_GMSR, C_GMSR, D_GMSR, R_GMSR, rho_GMSR, obj_plot] = CAPA_CoV_GMSR(K, W, P_T, H);
R_GMSR(R_GMSR<0) = 0;
min_GMSR = min(min(R_GMSR))
if W < 2
    sum_GMSR = sum(R_GMSR)
    var_GMSR = var(R_GMSR);
else
    sum_GMSR = sum(min(R_GMSR))
    var_GMSR = var(min(R_GMSR));
end


% [GMR_W, GMR_A_bar, GMR_B_bar, GMR_rho, GMR_R, GMR_R_e, W_e] = BCD_CoV_GMR(K, sigma_k, P_T, epsilon, H_S(1:K,1:K), H_S);
% 
% GMR_R_e(GMR_R_e<0) = 0;
% min_GMR_SSR = min(min(GMR_R_e))
% if W < 2
%     sum_GMR_SSR = sum(GMR_R_e)
%     var_GMR_SSR = var(GMR_R_e);
% else
%     sum_GMR_SSR = sum(min(GMR_R_e))
%     var_GMR_SSR = var(min(GMR_R_e));
% end


% [X_Sun_SSR, R_Sun, R_Sun_SSR] = CAPA_CoV_SSR_Sun(K, W, P_T, alpha_k, H);
% R_Sun_SSR(R_Sun_SSR<0) = 0;
% min_Sun_SSR = min(min(R_Sun_SSR))
% if W == 1
%     sum_Sun_SSR = sum(R_Sun_SSR)
%     var_Sun_SSR = var(R_Sun_SSR);
% else
%     sum_Sun_SSR = sum(min(R_Sun_SSR))
%     var_Sun_SSR = var(min(R_Sun_SSR));
% end


% [V_F_GMSR, R_F_GMSR] = CAPA_F_GMSR(K, W, sigma_k, P_T, 1e-3, F_H);
% R_F_GMSR(R_F_GMSR<0) = 0;
% min_F_GMSR = min(min(R_F_GMSR))
% if W == 1
%     sum_F_GMSR = sum(R_F_GMSR)
%     var_F_GMSR = var(R_F_GMSR);
% else
%     sum_F_GMSR = sum(min(R_F_GMSR))
%     var_F_GMSR = var(min(R_F_GMSR));
% end


% [V_F_MMSR, R_F_MMSR, obj_plot_F_MMSR] = CAPA_F_MMSR2(K, W, sigma_k, P_T, F_H, V_F_GMSR);
% R_F_MMSR(R_F_MMSR<0) = 0;
% min_F_MMSR = min(min(R_F_MMSR))
% if W == 1
%     sum_F_MMSR = sum(R_F_MMSR)
%     var_F_MMSR = var(R_F_MMSR);
% else
%     sum_F_MMSR = sum(min(R_F_MMSR))
%     var_F_MMSR = var(min(R_F_MMSR));
% end

