clc; clear; 
% close all;

scriptDir = fileparts(mfilename('fullpath'));
repositoryDir = fileparts(scriptDir);
generatedFigureDir = fullfile(repositoryDir, 'figures', 'generated');
generatedResultDir = fullfile(repositoryDir, 'results', 'generated');
if ~exist(generatedFigureDir, 'dir'), mkdir(generatedFigureDir); end
if ~exist(generatedResultDir, 'dir'), mkdir(generatedResultDir); end

% Parameters
r_c = [0,0,0]'; % the center of the CAPA (centered at the origin)
f = 2.4e9; % Frequency (Hz)
lambda = 3e8 / f; % Wavelength (m)
At = 0.25; % the CAPA Area (m^2)
Lx = sqrt(At); % Length of CAPA along x-axis (m)
Ly = sqrt(At); % Length of CAPA along y-axis (m)
L = [Lx, Ly, 0];
K = 10;
eta = 120*pi; % Intrinsic impedance of free space
uk = [0 1 0]'; % User Polarization Direction
uy = [0 1 0]'; % CAPA Polarization Direction
Ux = 5; % Range of the location of users along x-axis (-15m to 15m)
Uy = 5; % Range of the location of users along y-axis (-15m to 15m)
Uz_min = 15; % Minimum location along z-axis
Uz_max = 30; % Maximum location along z-axis
P_T = 0.1; % Transmit-power budget (A^2)
sigma = 5.6e-3; % The noise power 5.6 * 10^-3 V^2/m^2
alpha_k = ones(K,1);
M = 20; % The number of samples of the Gauss-Legendre quadrature

epsilon = 1e-3;
W = 3; % Number of eavesdroppers
kappa = 1;
ch = 2;

sigma_k = sigma * ones(K+W,1); % Noise variance vector


NumUsers = [8,9,10];
numRealizations = 500;

% load("Results_K_vs_Performance_Rician_mp.mat");
GMR_avg = zeros(length(NumUsers),3);
SSR_Sun_avg = zeros(length(NumUsers),3);
GMSR_avg = zeros(length(NumUsers),3);
F_GMSR_avg = zeros(length(NumUsers),3);
F_MMSR_avg = zeros(length(NumUsers),3);


users_locations_All = zeros(3,max(NumUsers)+W,numRealizations);
parfor uu = 1 : numRealizations
    users_locations_All(:,:,uu) = [-Ux + (Ux - (-Ux)) * rand(2, max(NumUsers)+W); Uz_min + (Uz_max - Uz_min) * rand(1, max(NumUsers)+W)];
end
% save("users_locations_Rician.mat","users_locations_All")
% load("users_locations.mat");

for k = 1 : length(NumUsers)
    K = NumUsers(k);
    
    GMR_temp = zeros(numRealizations,3);
    SSR_Sun_temp = zeros(numRealizations,3);
    GMSR_temp = zeros(numRealizations,3);
    F_GMSR_temp = zeros(numRealizations,3);
    F_MMSR_temp = zeros(numRealizations,3);
    
    sigma_k = sigma * ones(K+W,1);
    alpha_k = ones(K,1);
    parfor uu = 1 : numRealizations
            r = users_locations_All(:,[1:K,max(NumUsers)+1:max(NumUsers)+W],uu);
            [H, F_H, H_S] = Correlation_Matrix_Rician_mp(Lx, Ly, M, K+W, uk, uy, r, eta, lambda, sigma_k, kappa, ch);

            [GMR_W, GMR_A_bar, GMR_B_bar, GMR_rho, GMR_R, GMR_R_e, GMR_W_e] = BCD_CoV_GMR(K, sigma_k, P_T, 1e-3, H_S(1:K,1:K), H_S);
            GMR_sum = sum(GMR_R);
            GMR_min = min(GMR_R);
            GMR_var = var(GMR_R);
            GMR_R_e(GMR_R_e<0) = 0;
            min_GMR_SR = min(min(GMR_R_e));
            if W == 1
                sum_GMR_SR = sum(GMR_R_e);
                var_GMR_SR = var(GMR_R_e);
            else
                sum_GMR_SR = sum(min(GMR_R_e));
                var_GMR_SR = var(min(GMR_R_e));
            end
            GMR_temp(uu,:) = [min_GMR_SR, sum_GMR_SR, var_GMR_SR];

            [X_GMSR, A_GMSR, B_GMSR, C_GMSR, D_GMSR, R_GMSR, rho_GMSR, obj_plot] = CAPA_CoV_GMSR(K, W, P_T, H);
            R_GMSR(R_GMSR<0) = 0;
            min_GMSR = min(min(R_GMSR));
            if W == 1
                sum_GMSR = sum(R_GMSR);
                var_GMSR = var(R_GMSR);
            else
                sum_GMSR = sum(min(R_GMSR));
                var_GMSR = var(min(R_GMSR));
            end
            GMSR_temp(uu,:) = [min_GMSR, sum_GMSR, var_GMSR];

            [X_Sun_SSR, R_Sun, R_Sun_SSR] = CAPA_CoV_SSR_Sun(K, W, P_T, alpha_k, H);
            R_Sun_SSR(R_Sun_SSR<0) = 0;
            min_Sun_SSR = min(min(R_Sun_SSR));
            if W == 1
                sum_Sun_SSR = sum(R_Sun_SSR);
                var_Sun_SSR = var(R_Sun_SSR);
            else
                sum_Sun_SSR = sum(min(R_Sun_SSR));
                var_Sun_SSR = var(min(R_Sun_SSR));
            end
            SSR_Sun_temp(uu,:) = [min_Sun_SSR, sum_Sun_SSR, var_Sun_SSR];


            [V_F_GMSR, R_F_GMSR] = CAPA_F_GMSR(K, W, sigma_k, P_T, 1e-3, F_H);
            R_F_GMSR(R_F_GMSR<0) = 0;
            min_F_GMSR = min(min(R_F_GMSR));
            if W == 1
                sum_F_GMSR = sum(R_F_GMSR);
                var_F_GMSR = var(R_F_GMSR);
            else
                sum_F_GMSR = sum(min(R_F_GMSR));
                var_F_GMSR = var(min(R_F_GMSR));
            end
            F_GMSR_temp(uu,:) = [min_F_GMSR, sum_F_GMSR, var_F_GMSR];

            [V_F_MMSR, R_F_MMSR, obj_plot] = CAPA_F_MMSR2(K, W, sigma_k, P_T, F_H, V_F_GMSR);
            R_F_MMSR(R_F_MMSR<0) = 0;
            min_F_MMSR = min(min(R_F_MMSR));
            if W == 1
                sum_F_MMSR = sum(R_F_MMSR);
                var_F_MMSR = var(R_F_MMSR);
            else
                sum_F_MMSR = sum(min(R_F_MMSR));
                var_F_MMSR = var(min(R_F_MMSR));
            end
            F_MMSR_temp(uu,:) = [min_F_MMSR, sum_F_MMSR, var_F_MMSR];
            
    end
    GMR_avg(k,:) = mean(GMR_temp);
    SSR_Sun_avg(k,:) = mean(SSR_Sun_temp);
    GMSR_avg(k,:) = mean(GMSR_temp);
    F_GMSR_avg(k,:) = mean(F_GMSR_temp);
    F_MMSR_avg(k,:) = mean(F_MMSR_temp);
end

figMSR = figure('Color', 'w');
hold on
b = bar(NumUsers,[F_MMSR_avg(:,1), GMSR_avg(:,1), F_GMSR_avg(:,1), SSR_Sun_avg(:,1), GMR_avg(:,1)],'grouped');
xlabel('Number of Users (K)');
ylabel('Minimum Secrecy Rate (bit/s/Hz)');
% title('Comparison of Minimum Rates');
legend("F-MMSR","Proposed Algorithm","F-GMSR", "SSR-Sun[6]", "GMR[10]",...
    'Location', 'northoutside', ...
    'NumColumns', 2, ...
    'FontSize',10, ...
    'Box', 'on');
grid on;
set(gca, 'FontSize', 15);
selectedGroups = [2, 3];

% Exact locations and values of the selected SSR bars
xArrow = b(4).XEndPoints(selectedGroups);
yArrow = b(4).YEndPoints(selectedGroups);

% Vertical positions of the labels and arrow beginnings
yLimits = ylim;
yRange  = diff(yLimits);

textHeight  = yLimits(1) + 0.48*yRange;
arrowHeight = yLimits(1) + 0.29*yRange;

for n = 1:length(selectedGroups)

    % Add the numerical label
    text(xArrow(n), textHeight, ...
        sprintf('MSR\n(SSR)\n= %.3g', yArrow(n)), ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 15, ...
        'Interpreter', 'tex', ...
        'Color', 'k');

    % Arrow pointing to the exact bar value
    quiver(xArrow(n), arrowHeight, ...
        0, yArrow(n) - arrowHeight, ...
        0, ...
        'Color', 'k', ...
        'LineWidth', 1.5, ...
        'MaxHeadSize', 0.15, ...
        'HandleVisibility', 'off');
end
hold off
exportgraphics(figMSR, ...
    fullfile(generatedFigureDir, 'Figure_3a_MSR.png'), ...
    'Resolution', 300);


figSSR = figure('Color', 'w');
bar(NumUsers,[F_MMSR_avg(:,2), GMSR_avg(:,2), F_GMSR_avg(:,2), SSR_Sun_avg(:,2), GMR_avg(:,2)])
xlabel('Number of Users (K)');
ylabel('Sum Secrecy Rate (bit/s/Hz)');
% title('Comparison of Sum Rates');
legend("F-MMSR","Proposed Algorithm","F-GMSR", "SSR-Sun[6]", "GMR[10]",...
    'Location', 'northoutside', ...
    'NumColumns', 2, ...
    'FontSize',10, ...
    'Box', 'on');
grid on;
set(gca, 'FontSize', 15);
ylim([10 50])
exportgraphics(figSSR, ...
    fullfile(generatedFigureDir, 'Figure_3b_SSR.png'), ...
    'Resolution', 300);

figVariance = figure('Color', 'w');
bar(NumUsers,[F_MMSR_avg(:,3), GMSR_avg(:,3), F_GMSR_avg(:,3), SSR_Sun_avg(:,3), GMR_avg(:,3)])
xlabel('Number of Users (K)');
ylabel('Secrecy Rate Variance (bit/s/Hz)^2');
% title('Comparison of Rates Distribution Variance');
legend("F-MMSR","Proposed Algorithm","F-GMSR", "SSR-Sun[6]", "GMR[10]",...
    'Location', 'best', ...
    'NumColumns', 2, ...
    'Box', 'on');
grid on;
set(gca, 'FontSize', 15);
exportgraphics(figVariance, ...
    fullfile(generatedFigureDir, 'Figure_3_extra_rate_variance.png'), ...
    'Resolution', 300);



save(fullfile(generatedResultDir, ...
        'Results_K_vs_Performance_Rician_mp.mat'), ...
        'NumUsers', 'numRealizations', 'GMR_avg', 'F_MMSR_avg', ...
        'F_GMSR_avg', 'SSR_Sun_avg', 'GMSR_avg');
