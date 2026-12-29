function [v_r, nu, y, yhist, Ghist] = coupledCommOpt_conv(h_AP_UAV, h_AP_RIS, h_RIS_UAV, ...
    h_AP_GUE, h_AP_RIS_GUE_init, eta_K, eta_GUE, rho_K, noise_DL, N, M, Kg, ...
    num_outer, num_inner, G)
% =========================================================================
% coupledCommOpt_conv.m -- convergence-plot-only variant of
% coupledCommOpt.m, mathematically identical to it (same objective, same
% per-element line search, same Dinkelbach outer loop) but algorithmically
% faster: the original recomputes h_bar_K = h0K + sum_n(...) from scratch
% (an O(N) loop) for EVERY one of the O(N*G*2) per-sweep candidates, i.e.
% O(N^2*G) work per sweep. Here the "all other elements" contribution to
% h_bar_K is maintained as a running M-vector and only the current
% element's own term is swapped in per candidate, i.e. O(N*G*M) work per
% sweep (M=30 << N=80-200). This is required to run the many more
% outer/inner iterations (20x5 vs. production's 4x2) needed for a
% convergence trace in reasonable time -- production's small 4x2 budget
% never made the O(N^2*G) cost of the original noticeable.
%
% Verified numerically equivalent to coupledCommOpt.m (see
% Fig_convergence_alg2_generate.m's header) to double-precision agreement.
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

    % Vectorized over a whole M x C batch of candidate hK columns at once
    % (identical formula to ABfromHbarK, just batched) -- avoids an
    % Octave-level loop over each of the 2*G per-element candidates.
    function [Av,Bv] = ABfromHbarK_batch(hKm)
        Av = (sum(sqrt(eta_K) .* (rho_K + hKm.*conj(hKm)), 1)).^2;              % 1 x C
        xiKK = sum(eta_K .* (rho_K.^2 + 2*rho_K.*abs(hKm).^2 + abs(hKm).^4), 1); % 1 x C
        xiKg_sum = zeros(1,size(hKm,2));
        for g=1:Kg
            xiKg_sum = xiKg_sum + sum(eta_GUE(:,g) .* ( rho_GUE(:,g).*rho_K + hKm.*conj(hKm).*rho_GUE(:,g) ...
                        + h_bar_GUE(:,g).*conj(h_bar_GUE(:,g)).*rho_K + abs(conj(h_bar_GUE(:,g)).*hKm).^2 ), 1);
        end
        Bv = xiKK + xiKg_sum - (sum(sqrt(eta_K).*abs(hKm).^2, 1)).^2 + noise_DL;  % 1 x C
    end

% hK_curr = h_bar_K for the CURRENT full (v_r,nu); maintained incrementally.
hK_curr = h0K;
for nn=1:N
    hK_curr = hK_curr + 1i*nu(nn)*v_r(nn)*hAR(:,nn)*hRU(nn);
end
[A0,B0] = ABfromHbarK(hK_curr);
y = A0/B0;

yhist = zeros(num_outer,1);   % y = SINR_K(theta_r,nu) after each outer Dinkelbach iteration
Ghist = zeros(num_outer*num_inner,1);   % surrogate G(theta_r,nu)=A-y*B (Eq. 31a) after each INNER sweep,
                                          % y held fixed within the outer iteration (Proposition 2's claim)

theta_grid = amp*exp(1i*grid_ang);   % 1 x G, same candidate phases for every element

gi = 0;
for outer = 1:num_outer
    for inner = 1:num_inner
        for n = 1:N
            base_vec = 1i*hAR(:,n)*hRU(n);          % M x 1
            self_contrib = nu(n)*v_r(n)*base_vec;
            hK_base = hK_curr - self_contrib;       % contribution of all OTHER elements, M x 1

            corr_pos = base_vec * theta_grid;        % M x G  (nu_try = +1)
            hK_all = [hK_base + corr_pos, hK_base - corr_pos];   % M x 2G  ([+1 candidates, -1 candidates])

            [A_all, B_all] = ABfromHbarK_batch(hK_all);
            val_all = A_all - y*B_all;                % 1 x 2G
            [~, best_idx] = max(val_all);

            if best_idx <= G
                best_nu = 1; best_th = theta_grid(best_idx);
            else
                best_nu = -1; best_th = theta_grid(best_idx-G);
            end
            v_r(n) = best_th; nu(n) = best_nu;
            hK_curr = hK_all(:,best_idx);
        end
        [A_in,B_in] = ABfromHbarK(hK_curr);
        gi = gi+1;
        Ghist(gi) = A_in - y*B_in;   % y is the value fixed at the top of this outer iteration
    end
    [A,B] = ABfromHbarK(hK_curr);
    y = A/B;
    yhist(outer) = y;
end
end
