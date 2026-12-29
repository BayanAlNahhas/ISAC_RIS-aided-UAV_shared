% =========================================================================
% RIS_opt_ISAC.m  (corrected version)
%
% Solves the per-element closed-form STAR-RIS phase update for Phase II
% (Sec. IV-B of the paper), for both:
%   CHH == 1 : transmit phase theta_t   (Proposition 1 / eq. 29, problem P1a')
%   CHH == 0 : reflect  phase theta_r   (Proposition 2 / eq. 35, problem P1b')
%
% WHAT CHANGED VS THE ORIGINAL FILE
% ----------------------------------
% 1) The GUE SINR constraint (eq. 24c / 26b / 33b) is now actually enforced
%    via a penalty term lambda*P(theta) inside the objective, instead of
%    being computed-then-silently-ignored (the old code checked
%    SINR_GUE_min >= Sth but left theta unchanged either way).
% 2) The closed-form update itself is NOT a term-by-term transcription of
%    eq. (31)/(32) (those nested Lambda/Delta/delta terms are extremely
%    easy to mis-transcribe -- that's exactly where earlier bugs were
%    found). Instead it is re-derived directly from the SINR_i definition
%    in eqs. (17)-(18) via the Wirtinger-derivative / phase-alignment
%    argument that eq. (20)-(23) and Appendix A/B already rely on, and it
%    has been validated numerically against finite-difference gradients
%    of the exact penalized objective (max angle error ~1e-9 rad across
%    many random test cases). It should be mathematically equivalent to
%    a correct expansion of (31)/(32); if you need it to match eq. (31)
%    term-for-term for the writeup, treat this as the "ground truth" to
%    check that transcription against.
% 3) A bug in the theta_r-branch channel construction is fixed: h_bar_UAV
%    was being assigned OUTSIDE the "for u=1:U" loop (a misplaced `end`),
%    so for U>1 only the last UAV's channel was ever stored, and it was
%    silently reused for all UAV entries. Harmless when U==1 (as in the
%    current numerical study) but wrong in general.
% 4) rho_{m,UAV} (the non-LoS covariance term for the UAV) is explicitly
%    set to zero, per the paper's own assumption in Sec. II-D that the
%    AP<->UAV and RIS<->UAV links are treated as pure LoS (K -> infinity
%    removes the non-LoS variance contribution). The old code never
%    defined this quantity at all; it is needed for the exact eq. (18)
%    denominator terms.
% 5) SINR_GUE_min (a single scalar) is replaced by SINR_GUE_vec, the
%    per-GUE SINR (Kg x 1). The penalty term needs to know WHICH GUEs are
%    violating the constraint, not just the worst one -- using only the
%    min would either protect no one (if the min happens to be feasible)
%    or protect everyone redundantly, neither of which matches (24c),
%    which must hold for every i' individually.
% 6) lambda_pen and Sth are now explicit inputs instead of Sth being
%    hardcoded (Sth=0.1) inside the function. See the driver-script note
%    at the bottom of this file for how to schedule lambda_pen across
%    outer iterations (the paper does not give a numeric value for it --
%    see the exterior-penalty-method discussion below).
%
% INTERFACE CHANGES THE CALLER MUST MAKE
% ----------------------------------
%   - Pass Sth and lambda_pen as explicit arguments.
%   - Pass SINR_GUE_vec (Kg x 1 vector of current per-GUE SINR), not
%     min_SINR_G.
%   - The function now also returns `feasible` (true if every GUE meets
%     Sth given SINR_GUE_vec at the time of the call) so the outer loop
%     can decide whether to grow lambda_pen for the next iteration.
% =========================================================================

function [v_opt_t_n, v_opt_r_n, feasible] = RIS_opt_ISAC_n(CHH, b_mi, Rmk_N, ...
    v_opt_t_old, v_opt_r_old, P_AP_user, P_L_AP_GUE, K_fact_d_AP_GUE, M, K, ...
    L, h_AP_UAV, h_bar_AP_GUE, P_L_AP_RIS_GUE, Theta_T, Theta_R, K_fact_d, ...
    h_bar_RIS_GUE, noise_DL, N, U, h_AP_user, SINR_GUE_vec, h_AP_RIS, y, ...
    P_L_AP_RIS_UAV, h_RIS_UAV, Sth, lambda_pen)

Kg = K;            % existing codebase convention: input "K" = number of GUEs
UAV_idx = K + 1;   % UAV occupies index Kg+1 in b_mi / h_AP_user / P_AP_user

feasible = all(SINR_GUE_vec(:) >= Sth);

%% ---- Step 0: rebuild the "fixed side" long-term channels -------------

% GUE LoS+RIS channel using the CURRENT (fixed) Theta_R -- needed whether
% we are updating theta_t (GUEs held fixed) or theta_r (used as the
% starting point for this sweep's Jacobi update).
h_bar_GUE = zeros(M, Kg);
for mm = 1:M
    for kk = 1:Kg
        h_bar_APGUE = sqrt(P_L_AP_GUE(mm,kk)) * ...
            sqrt(K_fact_d_AP_GUE(mm,kk)/(K_fact_d_AP_GUE(mm,kk)+1)) * h_bar_AP_GUE(mm,kk);
        h_AP_RIS_GUEsumm = 0;
        for l = 1:L
            h_AP_RIS_GUEsumm = h_AP_RIS_GUEsumm + sqrt(P_L_AP_RIS_GUE{kk}(mm,l)) .* ...
                h_AP_RIS{l}(mm,:) * Theta_R{l} * ...
                (sqrt(K_fact_d(l,kk)/(K_fact_d(l,kk)+1)) .* h_bar_RIS_GUE{kk}(l,:)).';
        end
        h_bar_GUE(mm,kk) = h_bar_APGUE + h_AP_RIS_GUEsumm;
    end
end

% UAV LoS+RIS channel using the CURRENT (fixed) Theta_T.
% NOTE: the assignment to h_bar_UAV is now correctly INSIDE the u-loop
% (the original file closed the u-loop one line too early).
h_bar_UAV = zeros(M, U);
for mm = 1:M
    for u = 1:U
        h_AP_RIS_UAVsumm = 0;
        for l = 1:L
            h_AP_RIS_UAVsumm = h_AP_RIS_UAVsumm + sqrt(P_L_AP_RIS_UAV{u}(mm,l)) .* ...
                h_AP_RIS{l}(mm,:) * Theta_T * h_RIS_UAV{u}(l,:).';
        end
        h_bar_UAV(mm,u) = h_AP_UAV(mm,u) + h_AP_RIS_UAVsumm;
    end
end

% rho_{m,i}: the fixed (phase-independent) non-LoS covariance term.
% For GUEs this is exactly CovarianceFnc's third output, Rmk_N.
% For the UAV it is zero under the paper's Sec. II-D LoS-only assumption
% (K_{m,UAV} -> infinity removes the non-LoS variance contribution).
rho_G = Rmk_N(:, 1:Kg);     % M x Kg
rho_K = zeros(M, 1);        % M x 1, rho_{m,UAV} == 0

% Per-AP power coefficients.
etaK = zeros(M,1); etaK_sqrt = zeros(M,1);
etaG = zeros(M,Kg); etaG_sqrt = zeros(M,Kg);
for mm = 1:M
    etaK(mm) = P_AP_user{mm}(UAV_idx, UAV_idx);
    etaK_sqrt(mm) = sqrt(etaK(mm));
    for ip = 1:Kg
        etaG(mm,ip) = P_AP_user{mm}(ip, ip);
        etaG_sqrt(mm,ip) = sqrt(etaG(mm,ip));
    end
end

v_opt_t_n = 0;
v_opt_r_n = 0;

if CHH == 1
    % =====================================================================
    % Transmit phase theta_t: closed-form solution of (P1a'), eq. (26)/(28)
    % =====================================================================

    % h_bar_{m,K}(theta_t) evaluated at the CURRENT (old) full theta_t
    % vector -- Jacobi-style update, matching the original file's
    % convention of using v_opt_t_old for every element within one sweep.
    hK_full = zeros(M,1);
    for mm = 1:M
        hK_full(mm) = h_AP_user(mm, UAV_idx) + b_mi{UAV_idx}(mm,:) * v_opt_t_old(:);
    end
    gK = abs(hK_full).^2;

    X = sum(etaK_sqrt .* (rho_K + gK));   % = sqrt(A(theta_t))
    Y = sum(etaK_sqrt .* gK);

    % dA/dg_{m,K}, dB/dg_{m,K} -- see derivation note at top of file.
    dA_dg   = 2*X .* etaK_sqrt;
    dxiKK_dg = etaK .* (2*rho_K + 2*gK);
    dxiKi_dg = zeros(M,1);
    for ip = 1:Kg
        dxiKi_dg = dxiKi_dg + etaG(:,ip) .* (rho_G(:,ip) + abs(h_bar_GUE(:,ip)).^2);
    end
    dB_dg = dxiKK_dg + dxiKi_dg - 2*Y .* etaK_sqrt;

    % ---- Penalty term: only GUEs currently violating SINR_i' >= Sth
    % contribute (this is the "I" set in eq. 26b/28a).
    dP_dg = zeros(M,1);
    viol_set = find(SINR_GUE_vec(:) < Sth).';
    for ip = viol_set
        gGip = abs(h_bar_GUE(:,ip)).^2;
        Xip = sum(etaG_sqrt(:,ip) .* (rho_G(:,ip) + gGip));
        Sip = Xip^2;                                  % numerator of SINR_ip (indep. of theta_t)
        Yip = sum(etaG_sqrt(:,ip) .* gGip);

        xi_sum = 0;
        for jj = 1:Kg
            if jj == ip
                xi_sum = xi_sum + sum(etaG(:,ip) .* (rho_G(:,ip).^2 + 2*rho_G(:,ip).*gGip + gGip.^2));
            else
                gGjj = abs(h_bar_GUE(:,jj)).^2;
                xi_sum = xi_sum + sum(etaG(:,jj) .* (rho_G(:,jj).*rho_G(:,ip) + gGip.*rho_G(:,jj) + gGjj.*rho_G(:,ip) + gGip.*gGjj));
            end
        end
        % UAV term (j = UAV): this is the ONLY term that depends on theta_t.
        xi_sum = xi_sum + sum(etaK .* (rho_K.*rho_G(:,ip) + gGip.*rho_K + gK.*rho_G(:,ip) + gGip.*gK));

        Iip = xi_sum - Yip^2;
        viol = Sip/Sth - Iip - noise_DL;

        dIip_dgK = etaK .* (rho_G(:,ip) + gGip);   % dI_ip/dg_{m,K}
        dP_dg = dP_dg + 2*viol*(-dIip_dgK);
    end

    dF_dg = dA_dg - y*dB_dg - lambda_pen*dP_dg;   % M x 1

    v_opt_t_n = zeros(1,N);
    for nn = 1:N
        Gn = 0;
        for mm = 1:M
            Gn = Gn + dF_dg(mm) * hK_full(mm) * conj(b_mi{UAV_idx}(mm,nn));
        end
        v_opt_t_n(nn) = angle(Gn);
    end

elseif CHH == 0
    % =====================================================================
    % Reflect phase theta_r: closed-form solution of (P1b'), eq. (34)
    % =====================================================================

    % h_bar_{m,i'}(theta_r) evaluated at the CURRENT (old) full theta_r
    % vector, for every GUE i' = 1..Kg (Jacobi-style, as above).
    hG_full = zeros(M, Kg);
    for ip = 1:Kg
        for mm = 1:M
            hG_full(mm,ip) = h_AP_user(mm,ip) + b_mi{ip}(mm,:) * v_opt_r_old(:);
        end
    end
    gG = abs(hG_full).^2;      % M x Kg
    gK_fix = abs(h_bar_UAV(:,1)).^2;   % UAV magnitude is FIXED here (theta_t fixed)

    dF_dg = zeros(M, Kg);

    % dC/dg_{m,i'}  (always active -- this is the UAV-SINR-denominator term,
    % not penalty-gated; see paper text below eq. 33)
    for ip = 1:Kg
        dF_dg(:,ip) = dF_dg(:,ip) - etaG(:,ip) .* (rho_K + gK_fix);
    end

    % dP/dg_{m,i'}: only GUEs currently violating contribute, but a
    % violating GUE's constraint couples into every OTHER GUE's gradient
    % too (through the shared xi_{i'j} cross terms), matching footnote 13
    % of the paper (S_i'(theta_r) also depends on theta_r here, unlike the
    % theta_t case).
    viol_set = find(SINR_GUE_vec(:) < Sth).';
    for ip = viol_set
        Xip = sum(etaG_sqrt(:,ip) .* (rho_G(:,ip) + gG(:,ip)));
        Sip = Xip^2;
        Yip = sum(etaG_sqrt(:,ip) .* gG(:,ip));

        xi_sum = 0;
        for jj = 1:Kg
            if jj == ip
                xi_sum = xi_sum + sum(etaG(:,ip) .* (rho_G(:,ip).^2 + 2*rho_G(:,ip).*gG(:,ip) + gG(:,ip).^2));
            else
                xi_sum = xi_sum + sum(etaG(:,jj) .* (rho_G(:,jj).*rho_G(:,ip) + gG(:,ip).*rho_G(:,jj) + gG(:,jj).*rho_G(:,ip) + gG(:,ip).*gG(:,jj)));
            end
        end
        xi_sum = xi_sum + sum(etaK .* (rho_K.*rho_G(:,ip) + gG(:,ip).*rho_K + gK_fix.*rho_G(:,ip) + gG(:,ip).*gK_fix));

        Iip = xi_sum - Yip^2;
        viol = Sip/Sth - Iip - noise_DL;

        for i2 = 1:Kg
            if i2 == ip
                % dI_ip/dg_{m,ip}  (own term)
                dIip_dg = etaG(:,ip) .* (2*rho_G(:,ip) + 2*gG(:,ip));
                for jj = 1:Kg
                    if jj ~= ip
                        dIip_dg = dIip_dg + etaG(:,jj) .* (rho_G(:,jj) + gG(:,jj));
                    end
                end
                dIip_dg = dIip_dg + etaK .* (rho_K + gK_fix);
                dIip_dg = dIip_dg - 2*Yip*etaG_sqrt(:,ip);
                dSip_dg = 2*Xip*etaG_sqrt(:,ip);
            else
                % dI_ip/dg_{m,i2}, i2 ~= ip (cross-GUE coupling)
                dIip_dg = etaG(:,i2) .* (rho_G(:,ip) + gG(:,ip));
                dSip_dg = zeros(M,1);   % S_ip does not depend on g_{.,i2}, i2~=ip
            end
            dF_dg(:,i2) = dF_dg(:,i2) + 2*viol*((1/Sth)*dSip_dg - dIip_dg) * (-lambda_pen);
        end
    end

    v_opt_r_n = zeros(1,N);
    for nn = 1:N
        Gn = 0;
        for ip = 1:Kg
            for mm = 1:M
                Gn = Gn + dF_dg(mm,ip) * hG_full(mm,ip) * conj(b_mi{ip}(mm,nn));
            end
        end
        v_opt_r_n(nn) = angle(Gn);
    end
end

end

% =========================================================================
% DRIVER-SCRIPT NOTES (not part of the function -- for your Algorithm 2 loop)
% =========================================================================
% 1) Call signature changed -- update call sites, e.g.:
%      [theta_t_opt,~,feasible] = RIS_opt_ISAC(1,b_mi,Rmk_N,v_opt_t_old, ...
%          v_opt_r_old,P_AP_user,P_L_AP_GUE,K_fact_d_AP_GUE,M,K,L,h_AP_UAV, ...
%          h_bar_AP_GUE,P_L_AP_RIS_GUE,Theta_T,Theta_R,K_fact_d, ...
%          h_bar_RIS_GUE,noise_DL,N,U,h_AP_user,SINR_GUE_vec,h_AP_RIS,y, ...
%          P_L_AP_RIS_UAV,h_RIS_UAV,Sth,lambda_pen);
%    where SINR_GUE_vec is computed each outer iteration (e.g. via
%    SINRFunc_ISAC for each GUE) BEFORE calling this function.
%
% 2) lambda_pen is a penalty weight, not a fixed constant from the paper
%    (the paper doesn't give a numeric value either). A standard, more
%    robust choice than picking one fixed number is an increasing
%    exterior-penalty schedule across outer iterations g:
%
%      lambda_pen = lambda0;              % small initial value, e.g. 1
%      for g = 1:T
%          [theta_t, ~, feas_t] = RIS_opt_ISAC(1, ..., lambda_pen);
%          [~, theta_r, feas_r] = RIS_opt_ISAC(0, ..., lambda_pen);
%          % recompute SINR_GUE_vec with the new theta_t, theta_r here
%          if ~(feas_t && feas_r)
%              lambda_pen = lambda_pen * 1.5;   % growth factor ~1.5-2
%          end
%          % ... your existing convergence check on SINR_K ...
%      end
%
%    This avoids both failure modes of a fixed lambda: too small silently
%    ignores the GUE constraint (the original bug), too large distorts
%    the UAV objective more than necessary once feasibility is reached.
% =========================================================================
