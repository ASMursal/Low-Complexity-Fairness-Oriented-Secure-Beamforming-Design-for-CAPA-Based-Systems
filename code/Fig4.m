clc; clear; close all;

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
W = 3;
eta = 120*pi; % Intrinsic impedance of free space
uk = [0 1 0]'; % User Polarization Direction
uy = [0 1 0]'; % CAPA Polarization Direction
Ux = 5; % Range of the location of users along x-axis (-5m to 5m)
Uy = 5; % Range of the location of users along y-axis (-5m to 5m)
Uz_min = 15; % Minimum location along z-axis
Uz_max = 30; % Maximum location along z-axis
P_T = 0.1; % Transmit-power budget (A^2)
sigma = 5.6e-3; % The noise power 5.6 * 10^-3 V^2/m^2
alpha_k = 1/K * ones(K,1);
M = 20; % The number of samples of the Gauss-Legendre quadrature
epsilon = 1e-3;
delta = 0.02; % uncertainity level
kappa = 1;
ch = 2;

numRealizations = 500;
Power = 0.2 : 0.2 : 1;
Aper_size = 0.2 : 0.2 : 1;
%% Generate fully random legitimate-user and eavesdropper locations
users_locations_All = zeros(3,K+W,numRealizations);
parfor uu = 1 : numRealizations
    users_locations_All(:,:,uu) = [-Ux + (Ux - (-Ux)) * rand(2, K+W); Uz_min + (Uz_max - Uz_min) * rand(1, K+W)];
end
sigma_k = sigma * ones(K+W,1); % Noise variance vector

%% Parfor
GMSR_avg = zeros(length(Power),3,length(Aper_size));
for A = 1 : length(Aper_size)
    At = Aper_size(A);
    Lx = sqrt(At); % Length of CAPA along x-axis (m)
    Ly = sqrt(At); % Length of CAPA along y-axis (m)
    L = [Lx, Ly, 0];
    for P = 1 : length(Power)
        P_T = Power(P);
        GMSR_temp = zeros(numRealizations,3);
        parfor uu = 1 : numRealizations
            r = users_locations_All(:,:,uu);
            
            [H, F_H, H_S] = Correlation_Matrix_Rician_mp(Lx, Ly, M, K+W, uk, uy, r, eta, lambda, sigma_k, kappa, ch);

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

        end
        GMSR_avg(P,:,A) = mean(GMSR_temp);
   end
end
%% MSR and SSR versus total power

fig4 = figure('Color', 'w', 'Position', [100, 100, 1200, 455]);

tiledlayout(1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

% Legend entries
legendLabels = { ...
    '$\mathcal{B}=0.2\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.4\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.6\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.8\,\mathrm{m}^2$', ...
    '$\mathcal{B}=1\,\mathrm{m}^2$'};

% MATLAB default-style colors used in the screenshot
blueColor   = [0.0000, 0.4470, 0.7410];
redColor    = [0.8500, 0.3250, 0.0980];
yellowColor = [0.9290, 0.6940, 0.1250];
purpleColor = [0.4940, 0.1840, 0.5560];
greenColor  = [0.4660, 0.6740, 0.1880];

markers = {'d', 'p', 'p', 's', 'o'};

%% Left panel: Minimum secrecy rate

ax1 = nexttile;
hold(ax1, 'on');

% Colors arranged to reproduce the left panel in the screenshot
msrColors = [
    yellowColor
    redColor
    yellowColor
    purpleColor
    greenColor
];

hMSR = gobjects(1, 5);

for a = 1:5
    hMSR(a) = plot(ax1, Power, GMSR_avg(:,1,a), ...
        'Color', msrColors(a,:), ...
        'LineStyle', '-', ...
        'LineWidth', 3, ...
        'Marker', markers{a}, ...
        'MarkerSize', 9);

    % Fill the star/pentagram markers
    if a == 2 || a == 3
        hMSR(a).MarkerFaceColor = msrColors(a,:);
    else
        hMSR(a).MarkerFaceColor = 'none';
    end
end

xlabel(ax1, 'Total Power ($\mathrm{A}^2$)', ...
    'Interpreter', 'latex', ...
    'FontSize', 15);

ylabel(ax1, 'MSR (bit/s/Hz)', ...
    'Interpreter', 'latex', ...
    'FontSize', 15);

xlim(ax1, [0.2, 1]);
xticks(ax1, 0.2:0.2:1);

ylim(ax1, [0, 12]);
yticks(ax1, 0:2:12);

grid(ax1, 'on');
box(ax1, 'on');

set(ax1, ...
    'FontSize', 15, ...
    'LineWidth', 0.8, ...
    'TickLabelInterpreter', 'latex');

legend(ax1, hMSR, legendLabels, ...
    'Interpreter', 'latex', ...
    'Location', 'southeast', ...
    'NumColumns', 3, ...
    'FontSize', 15, ...
    'Box', 'on');

hold(ax1, 'off');


%% Right panel: Sum secrecy rate

ax2 = nexttile;
hold(ax2, 'on');

ssrColors = [
    blueColor
    redColor
    yellowColor
    purpleColor
    greenColor
];

hSSR = gobjects(1, 5);

for a = 1:5
    hSSR(a) = plot(ax2, Power, GMSR_avg(:,2,a), ...
        'Color', ssrColors(a,:), ...
        'LineStyle', '-', ...
        'LineWidth', 3, ...
        'Marker', markers{a}, ...
        'MarkerSize', 9);

    % Fill the star/pentagram markers
    if a == 2 || a == 3
        hSSR(a).MarkerFaceColor = ssrColors(a,:);
    else
        hSSR(a).MarkerFaceColor = 'none';
    end
end

xlabel(ax2, 'Total Power ($\mathrm{A}^2$)', ...
    'Interpreter', 'latex', ...
    'FontSize', 15);

ylabel(ax2, 'SSR (bit/s/Hz)', ...
    'Interpreter', 'latex', ...
    'FontSize', 15);

xlim(ax2, [0.2, 1]);
xticks(ax2, 0.2:0.2:1);

ylim(ax2, [35, 120]);
yticks(ax2, 40:20:120);

grid(ax2, 'on');
box(ax2, 'on');

set(ax2, ...
    'FontSize', 15, ...
    'LineWidth', 0.8, ...
    'TickLabelInterpreter', 'latex');

legend(ax2, hSSR, legendLabels, ...
    'Interpreter', 'latex', ...
    'Location', 'southeast', ...
    'NumColumns', 3, ...
    'FontSize', 15, ...
    'Box', 'on');

hold(ax2, 'off');

exportgraphics(fig4, ...
    fullfile(generatedFigureDir, 'Figure_4.png'), ...
    'Resolution', 300);

save(fullfile(generatedResultDir, ...
        'Results_Power_vs_Performance_Rician.mat'), ...
        'Power', 'Aper_size', 'numRealizations', 'GMSR_avg');
