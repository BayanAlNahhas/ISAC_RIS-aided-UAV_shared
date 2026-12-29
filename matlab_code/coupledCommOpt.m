function [v_r, nu, y, yhist] = coupledCommOpt(h_AP_UAV, h_AP_RIS, h_RIS_UAV, ...
    h_AP_GUE, h_AP_RIS_GUE_init, eta_K, eta_GUE, rho_K, noise_DL, N, M, Kg, ...
    num_outer, num_inner, G)
% =========================================================================
% coupledCommOpt.m -- Phase II coupled STAR-RIS communication (paper
% Algorithm 2, updated "Coupled Communication Design" section).
% -------------------------------------------------------------------
% Maximizes SINR_K(theta_r,nu) = A/B (Eq. 29-30) subject to the physical
% coupling theta_t,n = j*nu_n*theta_r,n, |theta_r,n| = 1/sqrt(2), via
% Dinkelbach's method (outer loop over the auxiliary variable y) with an
% inner per-element line search (the coupled objective is quartic in
% theta_r,n and can be multimodal, so -- as in the paper's own Prop. 2 --
% a line search is used rather than a closed-form step).
%
% Approximation for tractability: the GUE-side combining channel
% h_bar_GUE = h_AP_GUE + h_AP_RIS_GUE (which also depends on the same
% physical Theta_r) is held FIXED at its initial value (h_AP_RIS_GUE_init)
% for the whole optimization, rather than re-derived as theta_r changes.
% This is a Gauss-Seidel-style simplification: the UAV-side combining term
% h_bar_mK is updated exactly (running sum) as each element is swept, but
% the (typically much smaller, N-averaged) effect of the same sweep on any
% single GUE's channel is not re-propagated within this call. The explicit
% GUE-QoS penalty is also NOT enforced here (same scoped simplification as
% coupledSensingOpt.m); GUE SINR should be checked post-hoc.
% =========================================================================
amp = 1/sqrt(2);
hAR = h_AP_RIS{1};                  % M x N
hRU = h_RIS_UAV{1}(1,:).';           % N x 1
h0K = h_AP_UAV(:);                   % M x 1

v_r = amp*ones(N,1);
nu  = ones(N,1);

h_bar_GUE = h_AP_GUE + h_AP_RIS_GUE_init;   % M x Kg, frozen for this call
rho_GUE = rho_K(1)*ones(M,Kg);              % same fixed-amplitude argument as the UAV side

grid_ang = linspace(0,2*pi,G+1); grid_ang(end) = [];

    function hK = computeHbarK(vr_,nu_)
        hK = h0K;
        for nn=1:N
            hK = hK + 1i*nu_(nn)*vr_(nn)*hAR(:,nn)*hRU(nn);
        end
    end

    function [A,B] = ABfromHbarK(hK)
        A = (sum(sqrt(eta_K) .* (rho_K + hK.*conj(hK))))^2;
        xiKK = sum(eta_K .* (rho_K.^2 + 2*rho_K.*abs(hK).^2 + abs(hK).^4));
        xiKg = zeros(Kg,1);
        for g=1:Kg
            xiKg(g) = sum(eta_GUE(:,g) .* ( rho_GUE(:,g).*rho_K + hK.*conj(hK).*rho_GUE(:,g) ...
                        + h_bar_GUE(:,g).*conj(h_bar_GUE(:,g)).*rho_K + abs(conj(h_bar_GUE(:,g)).*hK).^2 ));
        end
        B = xiKK + sum(xiKg) - (sum(sqrt(eta_K).*abs(hK).^2))^2 + noise_DL;
    end

h_bar_mK = computeHbarK(v_r,nu);
[A0,B0] = ABfromHbarK(h_bar_mK);
y = A0/B0;

yhist = zeros(num_outer,1);   % y = SINR_K(theta_r,nu) after each outer Dinkelbach iteration

for outer = 1:num_outer
    for inner = 1:num_inner
        for n = 1:N
            best_val = -inf; best_th = v_r(n); best_nu = nu(n);
            for nu_try = [1 -1]
                for a = 1:G
                    th = amp*exp(1i*grid_ang(a));
                    v_try = v_r; v_try(n) = th;
                    nu_try_vec = nu; nu_try_vec(n) = nu_try;
                    hK_try = computeHbarK(v_try, nu_try_vec);
                    [A,B] = ABfromHbarK(hK_try);
                    val = A - y*B;
                    if val > best_val
                        best_val = val; best_th = th; best_nu = nu_try;
                    end
                end
            end
            v_r(n) = best_th; nu(n) = best_nu;
        end
    end
    h_bar_mK = computeHbarK(v_r,nu);
    [A,B] = ABfromHbarK(h_bar_mK);
    y = A/B;
    yhist(outer) = y;
end
end
