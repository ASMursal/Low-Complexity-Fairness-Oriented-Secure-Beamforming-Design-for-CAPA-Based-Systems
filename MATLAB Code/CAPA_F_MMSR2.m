function [V, R, obj_plot] = CAPA_F_MMSR2(K, W, sigma, P_T, G, V_pre)

M = K;

%% Input parameters:
% G contains the channels between the users, eavesdropper and the CAPA,
% G(:,1:M) are the users channels, while G(:,end) is the eavesdropper
% channel
% V Contains the beamformer vectors V(:,m) is \alpha_m in the letter
% sigma is the variance, sigma(end) contains the noise varince for the
% eavesdropper
% P_T is the maximum transmit power 
obj_old = -inf;
[Nf, ~] = size(V_pre);
for w = 1 : W
    h_e(:,w) = G(:,K+w)/sqrt(sigma(K+w));
end
h_m = G(:,1:K) ./ sqrt(sigma(1:K))';
H_e = zeros(Nf,Nf,W);
for w = 1 : W
    H_e(:,:,w) = h_e(:,w) * h_e(:,w)';
end
H_m = zeros(Nf, Nf, K);
for m = 1 : K
    H_m(:,:,m) = h_m(:,m) * h_m(:,m)';
end
[SINR, SINR_e] = get_SINR(G, V_pre, sigma, K, W); % SINR for users, SINR_e for the eavesdropper with respect to the data to each user
R = log2(1 + SINR) - log2(1 + SINR_e); % Secrecy Rate
obj_new = min(min(R)); % Finding the minimum rate from the previous iteration (here from the initialized beamformer)
obj_plot = obj_new;
iter = 0;
while obj_new - obj_old > 1e-3
    obj_old = obj_new;
    iter = iter + 1;
    a = zeros(K,1);
    b = zeros(Nf,K);
    % Cm = zeros(Nf,Nf,M);
    ae = zeros(K,W);
    be = zeros(Nf,M,W);

        for w = 1 : W
            cce(w) = (1/(sum(abs(h_e(:,w)' * V_pre).^2)+1));
        end
        
        for m = 1 : K
            x_2 = abs(h_m(:,m)' * V_pre(:,m))^2;
            y_2 = sum(abs(h_m(:,m)' * V_pre).^2) - x_2;
            a(m) = log(1 + x_2/(y_2 + 1)) - x_2/(y_2 + 1) + 1/(x_2 + y_2 + 1);
            b(:,m) = H_m(:,:,m)' * V_pre(:,m)/(y_2 + 1);
            b_L(m) = x_2/((x_2 + y_2 + 1) * (y_2 + 1));
            for w = 1 : W
                x_e2 = abs(h_e(:,w)' * V_pre(:,m))^2;
                y_e2 = sum(abs(h_e(:,w)' * V_pre).^2) - x_e2;
                ae(m,w) = log(1 + x_e2/(y_e2 + 1)) + y_e2 - x_e2/((x_e2 + y_e2 + 1) * (y_e2 + 1));
                dd(m,w) = (y_e2 / (y_e2 + 1));
                be(:,m,w) = H_e(:,:,w)' * V_pre(:,m);
            end
            
        end
    cvx_begin quiet
    variables x De(M,W) CC(W)
    variable V(Nf,M) complex
    expressions R_m(M) R_em(M,W) be_sum(M,W) sumD(M,W) CCee(W)
    
    for w = 1 : W
        CCee(w) = cce(w) * sum(pow_abs(h_e(:,w)' * V,2));
    end
    for m = 1 : K
        R_m(m) = a(m) + 2 * real(b(:,m)' * V(:,m)) - b_L(m) * sum(pow_abs(h_m(:,m)' * V,2));
        for mm = 1 : M
            if mm ~= m
                for w = 1 : W
                    be_sum(m,w) = be_sum(m,w) + real(be(:,mm,w)' * V(:,mm));
                end
            end
        end
        sumD(m,1:W) = 0;
        for mm = 1 : K
            for w = 1 : W
                if mm ~= m
                    sumD(m,w) = sumD(m,w) + pow_abs(h_e(:,w)' * V(:,mm),2);
                end
            end
        end
        for w = 1 : W
            R_em(m,w) = ae(m,w) - 2 * be_sum(m,w) + CC(w) + dd(m,w) * De(m,w);
        end
    end


    maximize(x)
    
    subject to
        for w = 1 : W
            CC(w) >= CCee(w);
        end
        for m = 1 : K
            for w = 1 : W
                De(m,w) >= sumD(m,w);
            end
        end
        for m = 1 : K
            R_m(m) >= 0; 
            for w = 1 : W
                R_em(m,w) >= 0;
                R_m(m) - R_em(m,w) >= x;     
            end
        end
        pow_pos(norm(V, 'fro'),2) <= P_T;
    cvx_end
    
    [SINR, SINR_e] = get_SINR(G, V, sigma, K, W);
    R = log2(1 + SINR) - log2(1 + SINR_e);
    obj_new = min(min(R));
    obj_plot(iter + 1) = obj_new;
    
    
    V_pre = V;
end
[SINR, SINR_e] = get_SINR(G, V, sigma, K, W);
R = log2(1 + SINR) - log2(1 + SINR_e);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [SINR, SINR_e] = get_SINR(G, V, sigma, K, W)
SINR = zeros(1,K);
SINR_e = zeros(W,K);
for m = 1 : K
    SINR(m) = abs(G(:,m)' * V(:,m))^2/(sum(abs(G(:,m)' * V).^2) - abs(G(:,m)' * V(:,m))^2 + sigma(m));
    for w = 1 : W
        SINR_e(w,m) =  abs(G(:,K+w)' * V(:,m))^2/(sum(abs(G(:,K+w)' * V).^2) - abs(G(:,K+w)' * V(:,m))^2 + sigma(K+w));
    end
end
end

function V = get_initial_V(P_T, K, G)
    [Nf, ~] = size(G);
    V = zeros(Nf, K);  % Assuming last column is Eve
    U = null(G(:,end)'); % Nullspace of Eve

    for k = 1 : K
        V(:,k) = sqrt(P_T/K) * conj(G(:,k)) / norm(G(:,k))^2;
    end
end

function G = get_g_in(L, lambda, K, M, uk, uy, r, z, At)

    N(1) = ceil(L(1)/lambda);
    N(2) = ceil(L(2)/lambda);
    N(3) = ceil(L(3)/lambda);

    Nf = (2 * N(1) + 1) * (2 * N(2) + 1) * (2 * N(3) + 1);
    G = zeros(Nf,K); % The Channels Correlation Matrix

    % Gauss-Legendre points and weights for x and y
    [x_points, x_weights] = lgwt(M, -1, 1);

    nz = 0;
    for k = 1 : K
        idx = 0;
        for nx = -N(1) : N(1)
            for ny = -N(2) : N(2)
                idx = idx + 1;
                gi = 0;
                for ix = 1:M
                    sx = x_points(ix);
                    wx = x_weights(ix);
                    for iy = 1:M
                        sy = x_points(iy);
                        wy = x_weights(iy);
                        s = [sx*(L(1)/2), sy*(L(2)/2), 0]';
                        h_i = get_H(uk, uy, r(:,k), s, z, lambda);
                        phi_i = get_Fourier_basis(s, L, At, [nx, ny, nz]');
                        gi = gi + wx * wy *  (h_i * phi_i);
                    end
                end
                gi = gi * L(1) * L(2) / 4;
                G(idx, k) = gi;
            end    
        end
    end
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

    H = transpose(uk) * Greens_function(z, lambda, rk, s) * uy;

end

function G = Greens_function(z, lambda, r, s)

    G = -(1j * z * exp(-1j * 2 * pi * norm(r - s) / lambda))/(2 * lambda * norm(r - s)) * (eye(3) - (r - s)*(r - s)' / norm(r - s)^2);

end

function phi = get_Fourier_basis(s, L, At, n)

    x = (n(1)/L(1)) * (s(1)-L(1)/2);
    y = (n(2)/L(2)) * (s(2)-L(2)/2);
    % z = (n(3)/L(3)) * (s(3)-L(3)/2);
    z = 0;

    phi = (1/sqrt(At)) * exp(1j*2*pi * (x+y+z));
end