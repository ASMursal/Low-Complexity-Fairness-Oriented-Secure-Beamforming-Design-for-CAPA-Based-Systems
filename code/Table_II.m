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
kappa = 1;
numRealizations = 500;

delta = 0.0 : 0.01 : 0.1; % Uncertainty level
Power = 0.2 : 0.2 : 1;
Aper_size = 0.25 : 0.25 : 0.75;
%% Generate fully random legitimate-user and eavesdropper locations
users_locations_All = zeros(3,K+W,numRealizations);
parfor uu = 1 : numRealizations
    users_locations_All(:,:,uu) = [-Ux + (Ux - (-Ux)) * rand(2, K+W); Uz_min + (Uz_max - Uz_min) * rand(1, K+W)];
end
sigma_k = sigma * ones(K+W,1); % Noise variance vector

%% Parfor

imPerfect_R_min_temp = zeros(length(delta), length(Aper_size), numRealizations);
imPerfect_R_sum_temp = zeros(length(delta), length(Aper_size), numRealizations);
imPerfect_R_obj_temp = zeros(length(delta), length(Aper_size), numRealizations);

parfor uu = 1 : numRealizations
            r = users_locations_All(:,:,uu);
            
            local_R_imperfect_min = zeros(length(delta),length(Aper_size));
            local_R_imperfect_sum = zeros(length(delta),length(Aper_size));
            local_R_imperfect_obj = zeros(length(delta),length(Aper_size));
            
            % Random normalized perturbation fields
            u = (randn(M^2,K+W) + 1j*randn(M^2,K+W)) / sqrt(2);

            for A = 1 : length(Aper_size)
                At = Aper_size(A);
                Lx = sqrt(At); % Length of CAPA along x-axis (m)
                Ly = sqrt(At); % Length of CAPA along y-axis (m)
                L = [Lx, Ly, 0];

                [GG, w] = Correlation_vectors(Lx, Ly, M, K+W, uk, uy, r, eta, lambda, sigma_k, kappa);

                for d = 1 : length(delta)
    
                [H_perfect, H_imperfect, HH] = Correlation_Matrix_unc(delta(d), u, GG, w); % H_imperfect is the correlation matrix generated with imperfect channels
                   
                [R, R_unc, obj] = CAPA_CoV_GMSR_uncertianity(Lx, Ly, M, K, W, uk, uy, r, eta, lambda, sigma_k, P_T, H_perfect, H_imperfect, HH);
                    
                local_R_imperfect_min(d,A) = min(min(R_unc));
                local_R_imperfect_sum(d,A) = sum(min(R_unc));
                local_R_imperfect_obj(d,A) = obj;


                end
                    
             end
        imPerfect_R_min_temp(:,:,uu) = local_R_imperfect_min;
        imPerfect_R_sum_temp(:,:,uu) = local_R_imperfect_sum;
        imPerfect_R_obj_temp(:,:,uu) = local_R_imperfect_obj;
end
imPerfect_R_min = mean(imPerfect_R_min_temp,3);
imPerfect_R_sum = mean(imPerfect_R_sum_temp,3);
imPerfect_R_obj = mean(imPerfect_R_obj_temp,3);



%% Plot MSR versus uncertainty

figUncertaintyMSR = figure('Color', 'w');
plot(delta, imPerfect_R_min, 'LineWidth', 3);

xlabel('Uncertainty $\delta$', ...
    'Interpreter', 'latex', 'FontSize', 15);
ylabel('MSR (bit/s/Hz)', ...
    'Interpreter', 'latex', 'FontSize', 15);

grid on;
set(gca, 'FontSize', 15);

legend({ ...
    '$\mathcal{B}=0.25\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.50\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.75\,\mathrm{m}^2$'}, ...
    'Interpreter', 'latex', ...
    'Location', 'best', ...
    'FontSize', 15);

exportgraphics(figUncertaintyMSR, ...
    fullfile(generatedFigureDir, 'Table_II_MSR_vs_uncertainty.png'), ...
    'Resolution', 300);


%% Plot SSR versus uncertainty

figUncertaintySSR = figure('Color', 'w');
plot(delta, imPerfect_R_sum, 'LineWidth', 3);

xlabel('Uncertainty $\delta$', ...
    'Interpreter', 'latex', 'FontSize', 15);
ylabel('SSR (bit/s/Hz)', ...
    'Interpreter', 'latex', 'FontSize', 15);

grid on;
set(gca, 'FontSize', 15);

legend({ ...
    '$\mathcal{B}=0.25\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.50\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.75\,\mathrm{m}^2$'}, ...
    'Interpreter', 'latex', ...
    'Location', 'best', ...
    'FontSize', 15);

exportgraphics(figUncertaintySSR, ...
    fullfile(generatedFigureDir, 'Table_II_SSR_vs_uncertainty.png'), ...
    'Resolution', 300);


%% Plot objective function versus uncertainty

figUncertaintyObjective = figure('Color', 'w');
plot(delta, imPerfect_R_obj, 'LineWidth', 3);

xlabel('Uncertainty $\delta$', ...
    'Interpreter', 'latex', 'FontSize', 15);
ylabel('Objective function GMSR', ...
    'Interpreter', 'latex', 'FontSize', 15);

grid on;
set(gca, 'FontSize', 15);

legend({ ...
    '$\mathcal{B}=0.25\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.50\,\mathrm{m}^2$', ...
    '$\mathcal{B}=0.75\,\mathrm{m}^2$'}, ...
    'Interpreter', 'latex', ...
    'Location', 'best', ...
    'FontSize', 15);

exportgraphics(figUncertaintyObjective, ...
    fullfile(generatedFigureDir, ...
    'Table_II_objective_vs_uncertainty.png'), ...
    'Resolution', 300);

%% Display numerical results as a table in the Command Window

metricNames = ["MSR"; "SSR"; "Objective"];

numberOfApertures = length(Aper_size);
numberOfMetrics   = length(metricNames);

% Each aperture occupies three consecutive rows:
% MSR, SSR, and Objective
tableValues = zeros(numberOfApertures * numberOfMetrics, ...
                    length(delta));

apertureColumn = repelem(Aper_size(:), numberOfMetrics);
metricColumn   = repmat(metricNames, numberOfApertures, 1);

for A = 1:numberOfApertures

    firstRow = (A - 1) * numberOfMetrics + 1;

    tableValues(firstRow, :) = ...
        imPerfect_R_min(:, A).';

    tableValues(firstRow + 1, :) = ...
        imPerfect_R_sum(:, A).';

    tableValues(firstRow + 2, :) = ...
        imPerfect_R_obj(:, A).';
end

% Generate valid MATLAB column names from the existing delta vector
deltaColumnNames = compose("delta_%.2f", delta);
deltaColumnNames = matlab.lang.makeValidName(deltaColumnNames);

% Construct the MATLAB table
ResultsTable = array2table(tableValues, ...
    'VariableNames', cellstr(deltaColumnNames));

ResultsTable = addvars(ResultsTable, ...
    apertureColumn, metricColumn, ...
    'Before', 1, ...
    'NewVariableNames', {'Aperture_m2', 'Metric'});

fprintf('\n');
fprintf('============================================================\n');
fprintf('       Uncertainty Results for Different Aperture Sizes\n');
fprintf('============================================================\n\n');

disp(ResultsTable);

save(fullfile(generatedResultDir, 'Results_Uncertainty.mat'), ...
            'delta', 'Aper_size', 'numRealizations', ...
            'imPerfect_R_min', 'imPerfect_R_sum', ...
            'imPerfect_R_obj', 'ResultsTable');




function [GG, w] = Correlation_vectors(Lx, Ly, M, K, uk, uy, rk, z, lambda, sigma, kappa)
    Ux = 5;
    Uy = 5;
    Uz_min = 5;
    Uz_max = 15;
    Ls = 4; % Number of scatters

    At = Lx * Ly;
    H = zeros(K,K);
    k0 = 2*pi/lambda;
    % Gauss-Legendre points and weights
    [x_points, x_weights] = lgwt(M, -Lx/2, Lx/2);
    [y_points, y_weights] = lgwt(M, -Ly/2, Ly/2);

    % Total number of aperture samples
    Np = M * M;

    % Store sampled channels for all users at all aperture points
    Hs_los = zeros(Np, K);
    Hs_nlos = Hs_los;

    % Build aperture sample coordinates and quadrature weights

    [X, Y] = meshgrid(x_points, y_points);

    S = [X(:).'; 
         Y(:).'; 
         zeros(1, M^2)];

    w = kron(x_weights(:), y_weights(:)).';

    beta_k = -1j * z * k0;
    for k = 1:K
        % LoS part sampled over aperture
        h_los = zeros(Np,1);
        h_nlos = h_los;
        scatters = [-Ux + (Ux - (-Ux)) * rand(2, Ls); Uz_min + (Uz_max - Uz_min) * rand(1, Ls)]; % Scatters locations
        alpha_s = (randn(1,Ls) + 1j * randn(1,Ls))/sqrt(2);
        for p = 1:Np
            % h_los(p) = exp(-1j * k0 * norm(rk(:,k) - S(:,p)))/(4 * pi * norm(rk(:,k) - S(:,p)));
            h_los(p) = uk' * Greens_function(z, lambda, rk(:,k), S(:,p)) * uy;
            h_nlos(p) = 0;
            for ss = 1 : Ls
                % h_nlos(p) = h_nlos(p) + ...
                %     exp(-1j * k0 * norm(scatters(:,ss) - S(:,p)))/(4 * pi * norm(scatters(:,ss) - S(:,p)))...
                %     * exp(-1j * k0 * norm(rk(:,k) - scatters(:,ss)))/(4 * pi * norm(rk(:,k) - scatters(:,ss)));
                h_nlos(p) = h_nlos(p) + alpha_s(ss) * ...
                    uk' * Greens_function(z, lambda, scatters(:,ss), S(:,p)) * ...
                    Greens_function(z, lambda, rk(:,k), scatters(:,ss)) * uy;
            end


        end
        Hs_los(:,k) = h_los;
        Hs_nlos(:,k) = 1/sqrt(Ls) * h_nlos;
    end
    W_mat = diag(w);

    G = beta_k * (sqrt(kappa/(kappa+1)) * Hs_los + sqrt(1/(kappa+1)) * Hs_nlos);
    GG = G ./ sqrt(sigma).';

end


function [H, H_imp, HH] = Correlation_Matrix_unc(delta, u, GG, w2d)

    % Ux = 5;
    % Uy = 5;
    % Uz_min = 5;
    % Uz_max = 15;
    % Ls = 4; % Number of scatters
    % 
    % At = Lx * Ly;
    % H = zeros(K,K);
    % k0 = 2*pi/lambda;
    % % Gauss-Legendre points and weights
    % [x_points, x_weights] = lgwt(M, -Lx/2, Lx/2);
    % [y_points, y_weights] = lgwt(M, -Ly/2, Ly/2);
    % 
    % % Total number of aperture samples
    % Np = M * M;
    % 
    % % Store sampled channels for all users at all aperture points
    % Hs_los = zeros(Np, K);
    % Hs_nlos = Hs_los;
    % 
    % % Build aperture sample coordinates and quadrature weights
    % 
    % [X, Y] = meshgrid(x_points, y_points);
    % 
    % S = [X(:).'; 
    %      Y(:).'; 
    %      zeros(1, M^2)];
    % 
    % W = kron(x_weights(:), y_weights(:)).';
    % 
    % beta_k = -1j * z * k0;
    % for k = 1:K
    %     % LoS part sampled over aperture
    %     h_los = zeros(Np,1);
    %     h_nlos = h_los;
    %     scatters = [-Ux + (Ux - (-Ux)) * rand(2, Ls); Uz_min + (Uz_max - Uz_min) * rand(1, Ls)]; % Scatters locations
    %     alpha_s = (randn(1,Ls) + 1j * randn(1,Ls))/sqrt(2);
    %     for p = 1:Np
    %         % h_los(p) = exp(-1j * k0 * norm(rk(:,k) - S(:,p)))/(4 * pi * norm(rk(:,k) - S(:,p)));
    %         h_los(p) = uk' * Greens_function(z, lambda, rk(:,k), S(:,p)) * uy;
    %         h_nlos(p) = 0;
    %         for ss = 1 : Ls
    %             % h_nlos(p) = h_nlos(p) + ...
    %             %     exp(-1j * k0 * norm(scatters(:,ss) - S(:,p)))/(4 * pi * norm(scatters(:,ss) - S(:,p)))...
    %             %     * exp(-1j * k0 * norm(rk(:,k) - scatters(:,ss)))/(4 * pi * norm(rk(:,k) - scatters(:,ss)));
    %             h_nlos(p) = h_nlos(p) + alpha_s(ss) * ...
    %                 uk' * Greens_function(z, lambda, scatters(:,ss), S(:,p)) * ...
    %                 Greens_function(z, lambda, rk(:,k), scatters(:,ss)) * uy;
    %         end
    % 
    % 
    %     end
    %     Hs_los(:,k) = h_los;
    %     Hs_nlos(:,k) = 1/sqrt(Ls) * h_nlos;
    % end
    % W_mat = diag(W);
    % 
    % G = beta_k * (sqrt(kappa/(kappa+1)) * Hs_los + sqrt(1/(kappa+1)) * Hs_nlos);
    % GG = G ./ sqrt(sigma).';


    W_mat = diag(w2d);
    H = (GG' * W_mat * GG).';           % row z, col v = \hat h_{z,v}
  
    % Perturbation radius in the normalized domain
    eps_k = delta * sqrt(real(diag(H)));

    norm_u = sqrt(sum(w2d.' .* abs(u).^2));
    Delta = u .* (eps_k.' ./ norm_u);   % each column has weighted norm eps_k

    % Build impaired correlation matrix
    
        
    H_imp = ((GG + Delta)' * W_mat * (GG + Delta)).';

    HH = ((GG + Delta)' * W_mat * GG).';
    
end

function [x,w]=lgwt(N,a,b)

    % lgwt.m
    %
    % This script is for computing definite integrals using Legendre-Gauss 
    % Quadrature. Computes the Legendre-Gauss nodes and weights  on an interval
    % [a,b] with truncation order N
    %
    % Suppose you have a continuous function f(x) which is defined on [a,b]
    % which you can evaluate at any x in [a,b]. Simply evaluate it at all of
    % the values contained in the x vector to obtain a vector f. Then compute
    % the definite integral using sum(f.*w);
    %
    % Written by Greg von Winckel - 02/25/2004
    N=N-1;
    N1=N+1; N2=N+2;

    xu=linspace(-1,1,N1)';

    % Initial guess
    y=cos((2*(0:N)'+1)*pi/(2*N+2))+(0.27/N1)*sin(pi*xu*N/N2);

    % Legendre-Gauss Vandermonde Matrix
    L=zeros(N1,N2);

    % Derivative of LGVM
    Lp=zeros(N1,N2);

    % Compute the zeros of the N+1 Legendre Polynomial
    % using the recursion relation and the Newton-Raphson method

    y0=2;

    % Iterate until new points are uniformly within epsilon of old points
    while max(abs(y-y0))>eps


        L(:,1)=1;
        Lp(:,1)=0;

        L(:,2)=y;
        Lp(:,2)=1;

        for k=2:N1
            L(:,k+1)=( (2*k-1)*y.*L(:,k)-(k-1)*L(:,k-1) )/k;
        end

        Lp=(N2)*( L(:,N1)-y.*L(:,N2) )./(1-y.^2);   

        y0=y;
        y=y0-L(:,N2)./Lp;

    end

    % Linear map from[-1,1] to [a,b]
    x=(a*(1-y)+b*(1+y))/2;      

    % Compute the weights
    w=(b-a)./((1-y.^2).*Lp.^2)*(N2/N1)^2;
end

function G = Greens_function(z, lambda, r, s)

    % G = -(1j * z * exp(-1j * 2 * pi * norm(r - s) / lambda))/(2 * lambda * norm(r - s)) * (eye(3) - (r - s)*(r - s)' / norm(r - s)^2);
    G = exp(-1j * 2 * pi / lambda * norm(r - s))/(4 * pi * norm(r - s)) * (eye(3) - (r - s)*(r - s)' / norm(r - s)^2);

end
