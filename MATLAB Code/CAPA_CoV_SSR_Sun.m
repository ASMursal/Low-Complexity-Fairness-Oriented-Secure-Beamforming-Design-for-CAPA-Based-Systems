function [X, R_Sun, R] = CAPA_CoV_SSR_Sun(K, Q, P_T, alpha_k, H)
N = K + Q;
G_Gamma = P_T * sum(diag(H(K+1:K+Q, K+1:K+Q)));
X = sqrt(P_T/K) * H(:,1:K) ./ diag(H(:,1:K))';

[ep, et, beta_k, R] = get_R_Sun(X,K,G_Gamma);
R = max(R,0);
obj_new = sum(R);
obj_old = 0;
obj_plot = obj_new;
iter = 0;
while (obj_new - obj_old) > 1e-3
    iter = iter + 1;
    obj_old = obj_new;
    b = R>0;
    b = b .* alpha_k;
    a = get_a(b,ep,et);
    c = get_c(b,ep,et,beta_k,G_Gamma, N, K);
    Phi = get_Phi(c,H,K,N);
    lambda = 1;
    W = get_w(lambda, Phi, N, K);
    P = get_Power_total(a,lambda,W,Phi,K);
    if P ~= P_T
        if P < P_T
            lambda_min = 0;
            lambda_max = 1;
        else
            lambda_min = 1;
            lambda_max = 10000;
        end
        while (lambda_max - lambda_min > 1e-3)
            lambda_t = (lambda_max + lambda_min)/2;
            W = get_w(lambda_t, Phi, N, K);
            P = get_Power_total(a,lambda_t,W,Phi,K);
            if P < P_T
                lambda_max = lambda_t;
            else
                lambda_min = lambda_t;
            end
        end
        lambda = lambda_max;
        W = get_w(lambda, Phi, N, K);
        P = get_Power_total(a,lambda,W,Phi,K);
    end
    if P > P_T
        disp("Sun_SSR Power Violation")
    end
    X = get_X(a, lambda, W, H, b, ep, et, beta_k, G_Gamma, N, K);
    [ep, et, beta_k, R] = get_R_Sun(X,K,G_Gamma);
    R = max(R,0);
    obj_new = sum(R);
    obj_plot(iter + 1) = obj_new;
end
R_Sun = R;
R = get_R(X, K);
end

function c_k = get_c(b,ep,et,beta_k,G_Gamma, N, K)
Q = N - K;
c_k = zeros(N,K);
c_kk = sqrt(b .* (1 + ep) .* (abs(et).^2));
for k = 1 : K
    c_kq = sqrt((1 + beta_k(k))./(1+G_Gamma));
    c_k(:,k) = c_k(:,k) + [c_kk; c_kq * ones(Q,1)];
end
end

function Phi = get_Phi(c,H,K,N)
Phi = zeros(N,N,K);
for k = 1 : K
    Phi(:,:,k) = (c(:,k) * transpose(c(:,k))) .* H;
end
end

function W = get_w(lambda, Phi, N, K)
W = zeros(N,K);
for k = 1 : K
    W(:,k) = -((lambda * eye(N,N) + Phi(:,:,k))\Phi(:,k,k));
    W(k,k) = 1 + W(k,k);
end
end


function P = get_Power_total(a,lambda,W,Phi,K)

P = 0;
for k = 1 : K
    P = P + abs(a(k)/lambda)^2 * W(:,k)' * Phi(:,:,k) * W(:,k);
end
end

function H = Correlation_Matrix(Lx, Ly, M, K, uk, uy, rk, z, lambda, sigma)
    H = zeros(K,K); % The Channels Correlation Matrix

    % Gauss-Legendre points and weights for x and y
    [x_points, x_weights] = lgwt(M, -1, 1);

    for k = 1 : K
        for kk = 1 : K
            Hk = 0;
            for ix = 1:M
                for iy = 1:M
                    sx = x_points(ix);
                    sy = x_points(iy);
                    wx = x_weights(ix);
                    wy = x_weights(iy);
                    s = [sx*(Lx/2), sy*(Ly/2), 0]';
                    val_k = get_H(uk, uy, rk(:,k), s, z, lambda)/sqrt(sigma(k));
                    val_kk = get_H(uk, uy, rk(:,kk), s, z, lambda)/sqrt(sigma(kk));
                    Hk = Hk + wx * wy *  (val_kk * conj(val_k));
                end
            end
            Hk = Hk * Lx * Ly / 4;
            H(kk,k) = Hk;     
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

function R = get_R(X, M)
    W = size(X,1) - M;
    for i = 1 : M
        R_u(i) = log2(1 + (abs(X(i,i))^2/(sum(abs(X(i,:)).^2) - abs(X(i,i))^2 + 1)));
        for w = 1 : W
            R_e(w,i) = log2(1 + (abs(X(M+w,i))^2/(sum(abs(X(M+w,:)).^2) - abs(X(M+w,i))^2 + 1)));
        end
    end
    R = R_u - R_e;
end

function [ep, et, beta_k, R] = get_R_Sun(X,K,G_Gamma)
Q = size(X,1) - K;
R = zeros(K,1);
ep = R;
et = R;
beta_k = R;
X_abs2 = abs(X).^2;
for k = 1 : K
    Gamma_k = sum(X_abs2(K+1:K+Q,k));
    beta_k(k) = (G_Gamma - Gamma_k)/(1 + Gamma_k);
    gamma_k = X_abs2(k,k) / (sum(X_abs2(k,:)) - X_abs2(k,k) + 1);
    ep(k) = gamma_k;
    et(k) = X(k,k) / (sum(X_abs2(k,:)) + 1);
    R(k) = log2(1 + gamma_k) - log2(1 + Gamma_k);
end
end

function X = get_X(a, lambda, W, H, b, ep, et, beta_k, G_Gamma, N, K)
X = zeros(N,K);
Q = N - K;
phi_cok = sqrt(b .* (1 + ep) .* (abs(et).^2));
for k = 1 : K
    phi_coq = sqrt((1 + beta_k(k)) / (1 + G_Gamma));
    phi_co = [phi_cok ; phi_coq * ones(Q,1)];
    wk = W(:,k) .* phi_co;
    X(:,k) = (a(k)/lambda) * H * wk;
end
end

function a = get_a(b, ep, et)
a = sqrt(b .* (1 + ep)) .* et ./ abs(et);
a(isnan(a)) = 0;
end    
