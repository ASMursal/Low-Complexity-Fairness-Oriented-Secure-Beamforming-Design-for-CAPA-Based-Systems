function [H, F_H, H_S] = Correlation_Matrix_Rician_mp(Lx, Ly, M, K, uk, uy, rk, z, lambda, sigma, kappa, ch)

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
    
    W = kron(x_weights(:), y_weights(:)).';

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
    W_mat = diag(W);

    G = beta_k * (sqrt(kappa/(kappa+1)) * Hs_los + sqrt(1/(kappa+1)) * Hs_nlos);
    GG = G ./ sqrt(sigma).';
    H = (GG' * W_mat * GG).';           % row z, col v = \hat h_{z,v}
    H_S = (G' * W_mat * G).';

    if ch > 1
        F_H = get_F_channels([Lx,Ly,0], lambda, S, W, At, G);
    end
    
end
    


function R = generate_R_bar(S,lambda)
    Np = size(S, 2);
    k0 = 2*pi/lambda;
    C0 = 2 * pi / k0;
    % C0 = 1;
    mag_R = C0^2 * (1/(lambda^2));
    R = zeros(Np, Np);

    for m = 1:Np
        for n = 1:Np
            d = norm(S(:,m) - S(:,n));
            if d < 1e-12
                R(m,n) = mag_R;
            else
                R(m,n) = mag_R * sin(k0*d) / (k0*d);
            end
        end
    end

    % Numerical symmetrization
    R = (R + R') / 2;

    % Small diagonal loading for stability
    % R = R + 1e-10 * eye(Np);

end



function Z = zeta_matrix(Q, lambda)
% Q: M x 3 matrix, each row is one user position [x y z]
% Z: M x M matrix with entries zeta_{m,n}

    M = size(Q,1);
    Z = zeros(M,M);

    for m = 1:M
        for n = 1:M
            Z(m,n) = zeta_mn(Q(m,:), Q(n,:), lambda);
        end
    end
end

function zeta = zeta_mn(qm, qn, lambda)
% qm, qn: [x;y;z] or [x y z]
% lambda: wavelength

    k0 = 2*pi/lambda;

    dq = qm(:) - qn(:);
    dx = dq(1);
    dy = dq(2);
    dz = dq(3);

    rho = hypot(dx, dy);

    % exact same-user shortcut
    if rho < 1e-14 && abs(dz) < 1e-14
        zeta = 1;
        return;
    end

    % 1D integrand in u = cos(theta), u in [0,1]
    f_re = @(u) cos(k0*dz*u) ...
              .* besselj(0, k0*rho*sqrt(max(0,1-u.^2)));

    f_im = @(u) -sin(k0*dz*u) ...
              .* besselj(0, k0*rho*sqrt(max(0,1-u.^2)));

    zeta = integral(f_re, 0, 1, 'ArrayValued', true, ...
                    'AbsTol', 1e-10, 'RelTol', 1e-8) ...
         + 1j * integral(f_im, 0, 1, 'ArrayValued', true, ...
                    'AbsTol', 1e-10, 'RelTol', 1e-8);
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

function H = get_H(uk, uy, rk, s, z, lambda)

%     H = transpose(uk) * Greens_function(z, lambda, rk, s) * uy;
    H = exp(-1j * 2 * pi * norm(rk - s)/ lambda);

end

function G = Greens_function(z, lambda, r, s)

    % G = -(1j * z * exp(-1j * 2 * pi * norm(r - s) / lambda))/(2 * lambda * norm(r - s)) * (eye(3) - (r - s)*(r - s)' / norm(r - s)^2);
    G = exp(-1j * 2 * pi / lambda * norm(r - s))/(4 * pi * norm(r - s)) * (eye(3) - (r - s)*(r - s)' / norm(r - s)^2);

end

function G = get_F_channels(L, lambda, S, W, At, H)

    N(1) = ceil(L(1)/lambda);
    N(2) = ceil(L(2)/lambda);
    N(3) = ceil(L(3)/lambda); 

    nxv = -N(1):N(1);
    nyv = -N(2):N(2);

    [NX, NY] = meshgrid(nxv, nyv);
    nlist = [NX(:), NY(:)];

    x = S(1,:).';   % Np x 1
    y = S(2,:).';   % Np x 1

    phase = (x - L(1)/2) * (nlist(:,1).' / L(1)) + ...
            (y - L(2)/2) * (nlist(:,2).' / L(2));

    Phi = exp(1j * 2*pi * phase) / sqrt(At);

    G = Phi.' * (W(:) .* H);
end
