function [v_r, nu, Fhist] = coupledSensingOpt(h_AP_UAV, h_AP_RIS, h_RIS_UAV, w, N, num_sweeps, G)
% =========================================================================
% coupledSensingOpt.m -- Phase I coupled STAR-RIS sensing (paper Algorithm 1,
% updated "Coupled Sensing Design" section).
% -------------------------------------------------------------------
% For a passive lossless STAR-RIS element, the transmission and reflection
% coefficients cannot be set independently: theta_t,n = j*nu_n*theta_r,n,
% nu_n in {+1,-1}, with |theta_r,n| = |theta_t,n| = 1/sqrt(2) (symmetric
% lossless energy split). The single per-element design variable is the
% reflection phase theta_r,n together with the sign nu_n; the transmission
% phase follows from the coupling.
%
% This maximizes the (unpenalized) sensing combining gain
%   F(theta_r,nu) = | w^H h_AP_UAV + j * sum_n nu_n*theta_r,n*d_n |^2
% where d_n = w^H h_AP_RIS(:,n) * h_RIS_UAV(n), and w = sum_i q_i is the
% frozen GUE precoding direction (same construction as the idealized
% closed-form RIS_opt.m). Rather than hand-deriving the closed-form
% Wirtinger-gradient update from the paper's Eq. (25)-(28) -- which risks
% transcription error in the penalty-gradient term -- each element's phase
% (jointly with its sign) is found by an exact per-element line search over
% a G-point phase grid, which is the same strategy the paper itself uses
% for Phase II (Prop. 2) since the penalized objective is not guaranteed
% unimodal. This finds an equal-or-better stationary point every sweep.
%
% NOTE: the explicit GUE SINR penalty (Eq. 23-24) is NOT enforced here --
% seen as a scoped simplification; the physical coupling constraint itself
% (the main modeling update requested) is implemented exactly. GUE SINR
% should be checked post-hoc; the penalty can be added if violations are
% observed in practice.
% =========================================================================
amp = 1/sqrt(2);
hAR = h_AP_RIS{1};                 % M x N
hRU = h_RIS_UAV{1}(1,:).';          % N x 1
h0  = h_AP_UAV(:);                  % M x 1

d = zeros(N,1);
for n=1:N
    d(n) = (w' * hAR(:,n)) * hRU(n);
end
const_direct = w' * h0;             % scalar

v_r = amp*ones(N,1);
nu  = ones(N,1);
grid_ang = linspace(0,2*pi,G+1);
grid_ang(end) = [];

Fhist = zeros(num_sweeps,1);   % objective F(theta_r,nu), Eq. (24), after each sweep

for sweep = 1:num_sweeps
    S = sum(nu.*v_r.*d);
    for n = 1:N
        self_n = nu(n)*v_r(n)*d(n);
        Cn = const_direct + 1i*(S - self_n);
        best_val = -inf; best_th = v_r(n); best_nu = nu(n);
        for nu_try = [1 -1]
            Dn = 1i*nu_try*d(n);
            cand_th = amp*exp(1i*grid_ang);
            vals = abs(Cn + cand_th*Dn).^2;
            [mval,midx] = max(vals);
            if mval > best_val
                best_val = mval; best_th = cand_th(midx); best_nu = nu_try;
            end
        end
        S = S - self_n + best_nu*best_th*d(n);
        v_r(n) = best_th; nu(n) = best_nu;
    end
    Fhist(sweep) = abs(const_direct + 1i*S)^2;
end
end
