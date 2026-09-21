function [R_perfect, R_unc, obj] = CAPA_CoV_GMSR_uncertianity(Lx, Ly, M, K, W, uk, uy, r, eta, lambda, sigma, P_T, H_perfect, H_imperfect, HH)

% [H_perfect, H_imperfect] = Correlation_Matrix(Lx, Ly, M, K+W, uk, uy, r, eta, lambda, sigma, delta); % H_imperfect is the correlation matrix generated with imperfect channels

H = H_perfect;
X = sqrt(P_T/K) * H(:,1:K) ./ diag(H(:,1:K))';

R = get_R(X,K);
R = max(R,0);
R = R + 1e-3;
obj_new = exp(mean(log(R(:))));
beta = zeros(W,K);
obj_plot = obj_new;
beta = (obj_new ./ (W*K .* R));
obj_old = -inf;

ce = zeros(W,K);
A_u = zeros(K,1);
B_u = zeros(W,K);
C_u = zeros(K,1);
D_u = zeros(W,K);
iter = 0;
% for it = 1 : 100
while (obj_new - obj_old) > 1e-3/K
    iter = iter + 1;
    obj_old = obj_new;
    X_abs2 = abs(X).^2;
    for u = 1 : K
        for w = 1 : W
            ce(w,u) = 1/(1+1/(sum(X_abs2(K+w,:)) - X_abs2(K+w,u)));
        end
    end
    
    for u = 1 : K
        A_u(u) = sum(beta(:,u)) * X(u,u)/(sum(X_abs2(u,:))-X_abs2(u,u)+1);
        C_u(u) = sum(beta(:,u)) * (X_abs2(u,u)/((sum(X_abs2(u,:)) + 1)*(sum(X_abs2(u,:))-X_abs2(u,u)+1)));
        for w = 1 : W
            B_u(w,u) = X(K+w,u) * (sum(beta(w,:)) - beta(w,u));
            D_u(w,u) = sum(beta(w,:))/(sum(X_abs2(K+w,:)) + 1) + sum(ce(w,:) .* beta(w,:)) - ce(w,u) .* beta(w,u);
        end
    end

    [X, rho] = get_X_Bi(H, A_u, B_u, C_u,D_u,P_T,K);
    R = get_R(X,K);
    R = max(R,0);
    R = R + 1e-3;
    obj_new = exp(mean(log(R(:))));
    beta = (obj_new ./ (W*K .* R));
    obj_plot(iter + 1) = obj_new;
    if obj_new < obj_old
%         disp("=====CoV_GMSR doesn't have a monotonic increase=====")
    end
end
R = get_R(X,K);
R_perfect = max(R,0);



H = H_imperfect;
X = sqrt(P_T/K) * H(:,1:K) ./ diag(H(:,1:K))';

R = get_R(X,K);
R = max(R,0);
R = R + 1e-3;
obj_new = exp(mean(log(R(:))));
beta = zeros(W,K);
obj_plot = obj_new;
beta = (obj_new ./ (W*K .* R));
obj_old = -inf;

ce = zeros(W,K);
A_u = zeros(K,1);
B_u = zeros(W,K);
C_u = zeros(K,1);
D_u = zeros(W,K);
iter = 0;
% for it = 1 : 100
while (obj_new - obj_old) > 1e-3/K
    iter = iter + 1;
    obj_old = obj_new;
    X_abs2 = abs(X).^2;
    for u = 1 : K
        for w = 1 : W
            ce(w,u) = 1/(1+1/(sum(X_abs2(K+w,:)) - X_abs2(K+w,u)));
        end
    end
    
    for u = 1 : K
        A_u(u) = sum(beta(:,u)) * X(u,u)/(sum(X_abs2(u,:))-X_abs2(u,u)+1);
        C_u(u) = sum(beta(:,u)) * (X_abs2(u,u)/((sum(X_abs2(u,:)) + 1)*(sum(X_abs2(u,:))-X_abs2(u,u)+1)));
        for w = 1 : W
            B_u(w,u) = X(K+w,u) * (sum(beta(w,:)) - beta(w,u));
            D_u(w,u) = sum(beta(w,:))/(sum(X_abs2(K+w,:)) + 1) + sum(ce(w,:) .* beta(w,:)) - ce(w,u) .* beta(w,u);
        end
    end

    [X, rho] = get_X_Bi(H, A_u, B_u, C_u,D_u,P_T,K);
    R = get_R(X,K);
    R = max(R,0);
    R = R + 1e-3;
    obj_new = exp(mean(log(R(:))));
    beta = (obj_new ./ (W*K .* R));
    obj_plot(iter + 1) = obj_new;
    if obj_new < obj_old
%         disp("=====CoV_GMSR doesn't have a monotonic increase=====")
    end
end
[X] = get_X_from_perfect_H(HH, Lx, Ly, r, uk, uy, eta, lambda, X, K, W, A_u, B_u, C_u, D_u, rho, sigma);
R_unc = get_R(X,K);
R_unc = max(R_unc,0);
R = R_unc;
R(R==0) = 1e-3;
obj = exp(mean(log(R(:))));


end

function [X, rho] = get_X_Bi(H, A_u, B_u, C_u,D_u,P_T,K)
    W = size(H,1) - K;
    C = diag([C_u;zeros(W,1)]);
    X = zeros(K+W,K);
    rho = 1;

    % HC_inv = inv(eye(K+1) + H * C);
    for u = 1 : K
        % inv_mat = HC_inv - D_u(u) * (HC_inv * H(:,end) * e' * HC_inv)/(1 + D_u(u) * e' * HC_inv * H(:,end));
        sum_D = zeros(size(H));
        sum_B = zeros(size(H(:,end)));
        for w = 1 : W
            e = zeros(K+W,1);
            e(K+w) = 1;
            sum_D = sum_D + D_u(w,u) * H(:,K+w) * e';
            sum_B = sum_B + B_u(w,u) * H(:,K+w);
        end
        X(:,u) = ((rho * eye(K+W) + H * C + sum_D)) \ (A_u(u) * H(:,u) + sum_B);
    end

    Q = [diag(A_u); B_u] - C * X - [zeros(K,K); D_u] .* X;

    if real(trace(Q' * H * Q)) ~= P_T
        if real(trace(Q' * H * Q)) < P_T
            rho_min = 0;
            rho_max = 1;
        else
            rho_min = 1;
            rho_max = 10000;
        end
        while (rho_max - rho_min > 1e-3)

            rho_t = (rho_max + rho_min)/2;
            for u = 1 : K
                % inv_mat = HC_inv - D_u(u) * (HC_inv * H(:,end) * e' * HC_inv)/(1 + D_u(u) * e' * HC_inv * H(:,end));
                sum_D = zeros(size(H));
                sum_B = zeros(size(H(:,end)));
                for w = 1 : W
                    e = zeros(K+W,1);
                    e(K+w) = 1;
                    sum_D = sum_D + D_u(w,u) * H(:,K+w) * e';
                    sum_B = sum_B + B_u(w,u) * H(:,K+w);
                end
                X(:,u) = (rho_t * eye(K+W) + H * C + sum_D) \ (A_u(u) * H(:,u) + sum_B);
            end
            Q = [diag(A_u); B_u] - C * X - [zeros(K,K); D_u] .* X;
            if real(trace(Q' * H * Q))/(rho_t^2) < P_T
                rho_max = rho_t;
            else
                rho_min = rho_t;
            end
        end
        for u = 1 : K
            % inv_mat = HC_inv - D_u(u) * (HC_inv * H(:,end) * e' * HC_inv)/(1 + D_u(u) * e' * HC_inv * H(:,end));
            sum_D = zeros(size(H));
            sum_B = zeros(size(H(:,end)));
            for w = 1 : W
                e = zeros(K+W,1);
                e(K+w) = 1;
                sum_D = sum_D + D_u(w,u) * H(:,K+w) * e';
                sum_B = sum_B + B_u(w,u) * H(:,K+w);
            end
            X(:,u) = (rho_max * eye(K+W) + H * C + sum_D) \ (A_u(u) * H(:,u) + sum_B);
        end
        rho = rho_max;
        if rho == 10000
            disp("=======CoV_GMSR needs higher maximum value for rho=======")
        end
    end
end

function [H, H_imp] = Correlation_Matrix(Lx, Ly, M, K, uk, uy, rk, z, lambda, sigma, delta)

    H = zeros(K,K);

    [x_points, x_weights] = lgwt(M, -1, 1);
    [y_points, y_weights] = lgwt(M, -1, 1);

    % Build nominal correlation matrix
    for k = 1:K
        for kk = 1:K
            Hk = 0;
            for ix = 1:M
                for iy = 1:M
                    sx = x_points(ix);
                    sy = y_points(iy);
                    wx = x_weights(ix);
                    wy = y_weights(iy);

                    s = [sx*(Lx/2); sy*(Ly/2); 0];

                    val_k  = get_H(uk, uy, rk(:,k),  s, z, lambda) / sqrt(sigma(k));
                    val_kk = get_H(uk, uy, rk(:,kk), s, z, lambda) / sqrt(sigma(kk));

                    Hk = Hk + wx * wy * (val_kk * conj(val_k));
                end
            end
            H(kk,k) = Hk * (Lx * Ly / 4);
        end
    end

    % 2D quadrature weights for the aperture
    w2d = kron(y_weights, x_weights) * (Lx * Ly / 4);

    % Perturbation radius in the normalized domain
    eps_k = delta * sqrt(real(diag(H)));

    % Random normalized perturbation fields
    u = (randn(M^2,K) + 1j*randn(M^2,K)) / sqrt(2);
    norm_u = sqrt(sum(w2d .* abs(u).^2, 1));
    Delta = u .* (eps_k.' ./ norm_u);   % each column has weighted norm eps_k

    % Build impaired correlation matrix
    H_imp = zeros(K,K);
    for k = 1:K
        for kk = 1:K
            Hk = 0;
            for ix = 1:M
                for iy = 1:M
                    sx = x_points(ix);
                    sy = y_points(iy);
                    wx = x_weights(ix);
                    wy = y_weights(iy);

                    idx = (iy-1)*M + ix;
                    s = [sx*(Lx/2); sy*(Ly/2); 0];

                    val_k  = get_H(uk, uy, rk(:,k),  s, z, lambda) / sqrt(sigma(k)) + Delta(idx,k);
                    val_kk = get_H(uk, uy, rk(:,kk), s, z, lambda) / sqrt(sigma(kk)) + Delta(idx,kk);

                    Hk = Hk + wx * wy * (val_kk * conj(val_k));
                end
            end
            H_imp(kk,k) = Hk * (Lx * Ly / 4);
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

function [X3] = get_X_from_perfect_H(H, Lx, Ly, rk, uk, uy, z, lambda, X_imp, K, N, A_u, B_u, C_u, D_u, rho, sigma)

% X = zeros(N + K, K);
% 
% for k = 1:K
%     for kk = 1:N+K
% 
%         psi = @(s1,s2) arrayfun(@(x,y) ...
%         get_psi([x; y; 0], rk, uk, uy, z, lambda, X_imp, k, K, N, A_u, B_u, C_u, D_u, rho, sigma) *...
%         get_H(uk, uy, rk(:,kk), [x; y; 0], z, lambda)/sqrt(sigma(kk)), ...
%         s1, s2);
% 
%         val = integral2(psi, -Lx/2, Lx/2, -Ly/2, Ly/2);
% 
%         X(kk,k) = val;
%     end
% end


% X2 = zeros(N + K, K);
% for k = 1 : K
%     for kk = 1 : K + N
%         X2(kk,k) = (1/rho) * (A_u(k) * H(kk,k)...
%                     + sum(B_u(:,k) .* H(kk,K+1:K+N).')...
%                     - sum(C_u .* H(kk,1:K).' .* X_imp(1:K,k))...
%                     - sum(D_u(:,k) .* H(kk,K+1:K+N).' .* X_imp(K+1:K+N,k)));
%     end
% end

X3 = zeros(N + K, K);
for k = 1 : K
    X3(:,k) = (1/rho) * (A_u(k) * H(:,k)...
                    + H(:,K+1:K+N) * B_u(:, k)...
                        - H(:,1:K) * (C_u .* X_imp(1:K,k))...
                            - H(:, K+1:K+N) * (D_u(:,k) .* X_imp(K+1:K+N,k)));
end



end

function psi = get_psi(s, rk, uk, uy, z, lambda, X, k, K, N, A, B, C, D, rho, sigma)

term_1 = A(k) * conj(get_H(uk, uy, rk(:,k), s, z, lambda))/sqrt(sigma(k));
term_3 = 0;
for v = 1 : K
    term_3 = term_3 + C(v) * conj(get_H(uk, uy, rk(:,v), s, z, lambda))/sqrt(sigma(v)) * X(v,k);
end
term_2 = 0;
term_4 = 0;
for n = 1 : N
    term_2 = term_2 + B(n,k) * conj(get_H(uk, uy, rk(:,K+n), s, z, lambda))/sqrt(sigma(K+n));
    term_4 = term_4 + D(n,k) * conj(get_H(uk, uy, rk(:,K+n), s, z, lambda))/sqrt(sigma(K+n)) * X(K+n,k);
end

psi = (1/rho) * (term_1 + term_2 - term_3 - term_4);

end