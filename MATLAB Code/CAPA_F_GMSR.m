function [V, R] = CAPA_F_GMSR(K, W, sigma, P_T, epsilon,G)

Nf = size(G,1);
V = zeros(Nf, K); 
h_e = G(:,K+1:K+W)./sqrt(sigma(K+1:K+W))';
h_m = G(:,1:K) ./ sqrt(sigma(1:K))';

V = sqrt(P_T/K) * conj(h_m) ./ sum(abs(h_m).^2);

[SINR, SINR_e] = get_SINR(G, V, sigma, K, W);
R = log2(1 + SINR) - log2(1 + SINR_e);
R = max(R,0);
R = R + 1e-3;
obj_new = exp(mean(log(R(:))));
beta = zeros(W,K);
obj_plot = obj_new;
beta = (obj_new ./ (W*K .* R));
obj_old = -inf;
[Nf, K] = size(V);

H_e = zeros(Nf,Nf,W);
for w = 1 : W
    H_e(:,:,w) = h_e(:,w) * h_e(:,w)';
end
H_m = zeros(Nf, Nf, K);
for m = 1 : K
    H_m(:,:,m) = h_m(:,m) * h_m(:,m)';
end
iter = 0;
while obj_new - obj_old > epsilon
    iter = iter + 1;
    obj_old = obj_new;
    V_pre = V;
    b = zeros(Nf,K);
    be = zeros(Nf,K,W);
    Cm = zeros(Nf,Nf,K);
    Ce = zeros(Nf,Nf,W);
    De = zeros(Nf,Nf,K,W);
    for w = 1 : W
        ce = (1/(sum(abs(h_e(:,w)' * V_pre).^2)+1));
        Ce(:,:,w) = ce * H_e(:,:,w);
    end
    for m = 1 : K
        x_2 = abs(h_m(:,m)' * V_pre(:,m))^2;
        y_2 = sum(abs(h_m(:,m)' * V_pre).^2) - x_2;
        b(:,m) = (1/(y_2 + 1)) * H_m(:,:,m)' * V_pre(:,m);
        b_L = x_2/((x_2 + y_2 + 1) * (y_2 + 1));
        Cm(:,:,m) = b_L * H_m(:,:,m);
        for w = 1 : W
            x_e2 = abs(h_e(:,w)' * V_pre(:,m))^2;
            y_e2 = sum(abs(h_e(:,w)' * V_pre).^2) - x_e2;
            be(:,m,w) = H_e(:,:,w)' * V_pre(:,m);
            dd = (y_e2 / (y_e2 + 1));
            De(:,:,m,w) = dd * H_e(:,:,w);
        end
    end
    V = get_V(Cm,Ce,De,b,be,K,W,Nf,P_T,beta);
    [SINR, SINR_e] = get_SINR(G, V, sigma, K, W);
    R = log2(1 + SINR) - log2(1 + SINR_e);
    R = max(R,0);
    R = R + 1e-3;
    obj_new = exp(mean(log(R(:))));
    beta = obj_new ./ (W * K .* R);
    obj_plot(iter + 1) = obj_new;
    if obj_new < obj_old
        disp("=====F_GMSR doesn't have a monotonic increase=====")
    end
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [SINR, SINR_e] = get_SINR(G, V, sigma, M, W)
SINR = zeros(1,M);
SINR_e = zeros(W,M);
for m = 1 : M
    SINR(m) = abs(G(:,m)' * V(:,m))^2/(sum(abs(G(:,m)' * V).^2) - abs(G(:,m)' * V(:,m))^2 + sigma(m));
    for w = 1 : W
        SINR_e(w,m) =  abs(G(:,M+w)' * V(:,m))^2/(sum(abs(G(:,M+w)' * V).^2) - abs(G(:,M+w)' * V(:,m))^2 + sigma(M+w));
    end
end
end

function V = get_V(Cm,Ce,De,b,be,M,W,Nf,P_T,beta)
epsilon = 1e-3;
V = zeros(Nf,M);
Mat_sum = zeros(Nf,Nf);
be_sum = zeros(Nf,M);
for w = 1 : W
    for m = 1 : M
        Mat_sum = Mat_sum + beta(w,m) * (Cm(:,:,m) + Ce(:,:,w) + De(:,:,m,w));
        be_sum(:,m) = be_sum(:,m) + be(:,m,w) * (sum(beta(w,:)) - beta(w,m));
    end
end
sum_De_m = zeros(Nf,Nf,M);
for m = 1 : M
    for w = 1 : W
        sum_De_m(:,:,m) = sum_De_m(:,:,m) + beta(w,m) * De(:,:,m,w);
    end
end
rho = 1;
for m = 1 : M
    Mat_sum_m = Mat_sum - sum_De_m(:,:,m);
    V(:,m) = (Mat_sum_m + rho * eye(Nf)) \ (sum(beta(:,m)) * b(:,m) + be_sum(:,m));
end

if norm(V,'fro')^2 ~= P_T
    if norm(V,'fro')^2 > P_T
        rho_min = 1;
        rho_max = 1e3;
    else
        rho_min = 0;
        rho_max = 1;
    end
    while (rho_max - rho_min > epsilon)
        rho_t = (rho_max + rho_min)/2;
        for m = 1 : M
            Mat_sum_m = Mat_sum - sum_De_m(:,:,m);
            V(:,m) = (Mat_sum_m + rho_t * eye(Nf)) \ (sum(beta(:,m)) * b(:,m) + be_sum(:,m));
        end

        if norm(V,'fro')^2 < P_T
            rho_max = rho_t;
        else
            rho_min = rho_t;
        end
    end
    for m = 1 : M
        Mat_sum_m = Mat_sum - sum_De_m(:,:,m);
        V(:,m) = (Mat_sum_m + rho_max * eye(Nf)) \ (sum(beta(:,m)) * b(:,m) + be_sum(:,m));
    end
    rho = rho_max;
    if rho == 1000
       disp("=======F_GMSR needs higher maximum value for rho=======")
    end
end

end

