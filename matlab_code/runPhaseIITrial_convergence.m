function [rate_UAV, SINR_UAV, Theta_T, Theta_R, Ghist] = runPhaseIITrial_convergence(scheme, ...
    theta_al_true, theta_az_true, theta_al_assumed, theta_az_assumed, ...
    N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, ...
    AP_x_positions,AP_y_positions,AP_z_position, ...
    RIS_x_positions,RIS_y_positions,RIS_z_positions, ...
    APr_x_position,APr_y_position,APr_z_position, ...
    K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm)
% =========================================================================
% runPhaseIITrial_convergence.m
% -------------------------------------------------------------------
% Convergence-plot instrumented copy of runPhaseIITrial.m. Only difference
% from the original (used unmodified by Fig7_generate.m / Fig. 6): the
% 'coupled' branch's call to coupledCommOpt_conv runs a SINGLE outer
% Dinkelbach iteration (y fixed at its initial value) x CONV_NUM_INNER
% inner coordinate-ascent sweeps (vs. production's 4x2), and returns the
% per-inner-sweep surrogate objective trace Ghist = A-y*B (Eq. 31a) for
% Algorithm 2's convergence plot -- this directly validates Proposition
% 2's claim ("for fixed y the inner block coordinate ascent is monotone")
% without the outer Dinkelbach loop's y-sign complication (see
% Fig_convergence_alg2_generate.m's header). Not used by Fig7_generate.m.
%
% runPhaseIITrial.m
% -------------------------------------------------------------------
% Phase-II (Sec. III-B / Algorithm 2) STAR-RIS-aided DL communication,
% evaluated with an explicit true-vs-assumed UAV location split so it can
% reproduce every curve in the paper's Fig. 7:
%
%   theta_*_true     : the UAV's ACTUAL angular location (drives the real,
%                       physical h_AP_UAV/h_RIS_UAV channels used for the
%                       final achieved SINR).
%   theta_*_assumed  : the location the CPU has available to CONFIGURE the
%                       system with (drives RIS phase optimization and
%                       power control). Pass the same values as
%                       theta_*_true for the "perfect location" curves, or
%                       Algorithm 1's MUSIC estimate for "imperfect
%                       location (Alg. 2)".
%
%   scheme:
%     'starris' : STAR-RIS transmit/reflect phases jointly optimized via
%                 Algorithm 2 (RIS_opt_ISAC_n.m, the corrected Eq. 29/35
%                 closed form), using the ASSUMED-location channels for
%                 the optimization itself (mirrors a real system that only
%                 has its best location estimate to work with).
%     'random'  : STAR-RIS transmit/reflect phases fixed at a random
%                 configuration (not adapted to any location estimate) --
%                 the "unknown UAV location" benchmark.
%     'noRIS'   : STAR-RIS switched off entirely (Theta_T = Theta_R = 0)
%                 -- the "no STAR-RIS" benchmark.
%
% The achieved SINR is always computed by SINRFunc_ISAC.m using the TRUE
% channels for the physical link and the ASSUMED channels for the
% coherent-combining/precoding-mismatch term (its h_AP_UAV_est/
% h_RIS_UAV_est inputs) -- exactly the "perfect vs imperfect CSI" model
% SINRFunc_ISAC already implements. When theta_assumed == theta_true this
% mismatch term vanishes and the curve reduces to a genie-aided upper
% bound, matching the paper's "... with perf. UAV loc." curves.
% =========================================================================

M = size(AP_x_positions,1);

[dist_AP_UAV,dist_APr_UAV,P_L_AP_UAV,P_L_APr_UAV,dist_AP_RIS,theta_AP_RIS_al,theta_AP_RIS_az, ...
 dist_UAV_RIS,theta_RIS_UAV_al,theta_RIS_UAV_az,dist_AP_GUE,P_L_AP_GUE,dist_GUE_RIS,theta_GUE_RIS_al, ...
 theta_GUE_RIS_az,P_L_AP_RIS_GUE,UAV_z_position,dist_AP_UAV_horz,dist_UAV_RIS_horz,P_L_AP_RIS_UAV, ...
 theta_AP_UAV,P_L_RIS_UAV,dist_AP_RIS_horz,theta_APr_UAV_az,theta_APr_UAV_al,theta_AP_GUE,angle_max, ...
 dist_RIS_APr_horz,P_L_APr_RIS_UAV,P_L_APr_RIS] = Generate_setup_UAVCF_mMIMO_ISAC_fig5(L,K,M,U, ...
 P_Tm,P_T,squareLength,AP_x_positions,AP_y_positions,AP_z_position,RIS_x_positions,RIS_y_positions, ...
 RIS_z_positions,noise_DL,f_c,APr_x_position,APr_y_position,APr_z_position,theta_az_true,theta_al_true);

% f_c is in GHz (e.g. 1.9); convert to Hz for a physically meaningful
% wavelength. Without this, lambda ~= 1.58e8 m and the direct AP-UAV
% channel's phase term exp(-2*pi*j*theta/lambda) collapses to ~1
% regardless of angle, making the true-vs-assumed location mismatch
% invisible in the direct path (this was making "no STAR-RIS, perfect
% loc." and "no STAR-RIS, imperfect loc." come out identical). Scoped to
% this function only -- Figs 3/4/5's pipeline (runPhaseITrial.m) is
% unaffected.
c = 3e8; lambda = c/(f_c*1e9);

% Identity Theta1 used only to seed channelGeneration (its own internal
% cascaded AP-RIS-UAV term is recomputed below for every scheme anyway).
v_opt1 = ones(N,1); Theta1{1} = diag(v_opt1);

[h_AP_UAV,h_APr_UAV,h_AP_RIS,h_RIS_UAV,h_AP_GUE,h_RIS_GUE,h_AP_RIS_UAV,h_AP_RIS_GUE,K_fact_d_AP_GUE, ...
 K_fact_d,h_bar_AP_GUE,h_bar_RIS_GUE,h_APr_RIS_UAV,H_APr_RIS]=channelGeneration(UAV_z_position,dist_AP_UAV,lambda, ...
 P_L_AP_UAV,dist_APr_UAV,P_L_APr_UAV,theta_AP_RIS_al,theta_AP_RIS_az,theta_RIS_UAV_al,theta_RIS_UAV_az,dist_UAV_RIS, ...
 dist_AP_GUE,P_L_AP_GUE,dist_GUE_RIS,theta_GUE_RIS_al,theta_GUE_RIS_az,P_L_AP_RIS_UAV,theta_APr_UAV_az, ...
 theta_APr_UAV_al,Mmr,Mmr1,Mmr2,M,N,N1,N2,U,L,K,P_L_AP_RIS_GUE, Theta1,theta_AP_GUE,theta_AP_UAV,dist_RIS_APr_horz, ...
 P_L_APr_RIS_UAV);

% ---- assumed (possibly imperfect) UAV LoS channels, Sec. II-D pure-LoS ----
dist_APr_UAV_z = UAV_z_position - APr_z_position;
dist_APr_UAV_horz_a = dist_APr_UAV_z*tand(theta_al_assumed);
UAV_y_position_a = dist_APr_UAV_horz_a*cosd(theta_az_assumed);
UAV_x_position_a = dist_APr_UAV_horz_a*sind(theta_az_assumed);

dist_AP_UAV_horz_a = sqrt((AP_x_positions-UAV_x_position_a).^2+(AP_y_positions-UAV_y_position_a).^2);
dist_AP_UAV_z = UAV_z_position - AP_z_position;
theta_AP_UAV_a = rad2deg(atan(dist_AP_UAV_z./dist_AP_UAV_horz_a));
h_AP_UAV_est = sqrt(P_L_AP_UAV).*exp((-1i*2*pi*theta_AP_UAV_a)/lambda);

dist_UAV_RIS_horz_a = sqrt((UAV_x_position_a-RIS_x_positions).^2+(UAV_y_position_a-RIS_y_positions).^2);
dist_UAV_RIS_z = abs(RIS_z_positions-UAV_z_position);
theta_RIS_UAV_al_a = rad2deg(atan(dist_UAV_RIS_z/dist_UAV_RIS_horz_a));
theta_RIS_UAV_az_a = rad2deg(atan(abs(RIS_y_positions-UAV_y_position_a)/abs(RIS_x_positions-UAV_x_position_a)));
h_RIS1_UAV_a = kron([exp(1i*([1:N1]-1)*2*pi*cosd(theta_RIS_UAV_al_a)*sind(theta_RIS_UAV_az_a))].', ...
                     [exp(1i*([1:N2]-1)*2*pi*sind(theta_RIS_UAV_al_a)*sind(theta_RIS_UAV_az_a))].');
h_RIS_UAV_est{1}(1,:) = h_RIS1_UAV_a.';

% ---- power allocation, shared helper ----
    function P_AP_user = updatePower(Theta_R_, h_AP_UAV_, h_AP_RIS_UAV_)
        [Rmu_,Rmk_,~] = CovarianceFnc(P_L_AP_RIS_GUE,K_fact_d,h_AP_RIS,h_bar_RIS_GUE,Theta_R_,h_AP_UAV_, ...
            h_AP_RIS_UAV_,P_L_AP_GUE,K_fact_d_AP_GUE,h_bar_AP_GUE,M,K,L,U);
        Rmm_ = [Rmk_,Rmu_];
        P_AP_user = cell(M,1);
        for mm=1:M
            P_AP_user11 = sum(abs(Rmm_(mm,1:K+1)));
            P_AP_user{mm} = diag((pd)./P_AP_user11 * ones(1,K+1));
        end
    end

    function h_ARU = cascadedUAV(Theta_T_, h_RIS_UAV_use)
        h_ARU = zeros(M,U);
        for m=1:M
            acc=0;
            for l=1:L
                acc = acc + sqrt(P_L_AP_RIS_UAV{1}(m,l)).*h_AP_RIS{l}(m,:)*Theta_T_*h_RIS_UAV_use{1}(l,:).';
            end
            h_ARU(m,1)=acc;
        end
    end

Ghist = [];
switch scheme
case 'noRIS'
    Theta_T = zeros(N,N);
    Theta_R{1} = zeros(N,N);
    h_AP_RIS_UAV_true = zeros(M,U);
    P_AP_user = updatePower(Theta_R, h_AP_UAV, h_AP_RIS_UAV_true);

case 'random'
    % Only the UAV-directed transmit phases are random (unknown location
    % means the CPU has no target to steer Theta_T toward). Theta_R (GUE
    % service) doesn't depend on UAV location at all, so it stays at the
    % same non-random default used to seed 'starris' -- there's no reason
    % GUE-side reflection should degrade just because the UAV location is
    % unknown.
    Theta_T = diag((1/sqrt(2))*exp(1j*2*pi*rand(N,1)));
    Theta_R{1} = diag((1/sqrt(2))*ones(N,1));
    h_AP_RIS_UAV_true = cascadedUAV(Theta_T, h_RIS_UAV);
    P_AP_user = updatePower(Theta_R, h_AP_UAV, h_AP_RIS_UAV_true);

case 'coupled'
    % Coupled STAR-RIS communication (Algorithm 2, updated paper): single
    % per-element DOF theta_r,n with theta_t,n = j*nu_n*theta_r,n slaved to
    % it (Eq. 4), both at fixed amplitude 1/sqrt(2). Uses the ASSUMED
    % (possibly imperfect) UAV channel to drive the optimizer, same as
    % 'starris'.
    Theta_R{1} = diag((1/sqrt(2))*ones(N,1));
    Theta_T = diag((1i/sqrt(2))*ones(N,1));
    h_AP_RIS_UAV_true = cascadedUAV(Theta_T, h_RIS_UAV);
    P_AP_user = updatePower(Theta_R, h_AP_UAV, h_AP_RIS_UAV_true);

    h_AP_RIS_GUE_init = zeros(M,K);
    for k=1:K
        h_AP_RIS_GUE_init(:,k) = sqrt(P_L_AP_RIS_GUE{k}(:,1)) .* (h_RIS_GUE{k}(1,:) * Theta_R{1} * h_AP_RIS{1}.').';
    end

    eta_K = zeros(M,1); eta_GUE = zeros(M,K);
    for m=1:M
        eta_K(m) = P_AP_user{m}(K+1,K+1);
        for g=1:K
            eta_GUE(m,g) = P_AP_user{m}(g,g);
        end
    end
    rho_K = zeros(M,1);   % pure-LoS UAV assumption (Sec. II-D, K_{m,K} -> infinity)

    CONV_NUM_OUTER = 1;    % single outer Dinkelbach iteration: y fixed at its initial value,
                            % isolating the inner block-coordinate-ascent loop (Prop. 2)
    CONV_NUM_INNER = 25;   % inner coordinate-ascent sweeps (vs. production's 2, under 4 outer)
    % coupledCommOpt_conv.m: numerically identical to coupledCommOpt.m
    % (verified to ~1e-15 agreement) but O(N*G*M) per sweep instead of
    % O(N^2*G) -- needed to run many inner sweeps in reasonable time; see
    % Fig_convergence_alg2_generate.m's header for the verification.
    [v_r, nu_sign, ~, ~, Ghist] = coupledCommOpt_conv(h_AP_UAV_est, h_AP_RIS, h_RIS_UAV_est, ...
        h_AP_GUE, h_AP_RIS_GUE_init, eta_K, eta_GUE, rho_K, noise_DL, N, M, K, ...
        CONV_NUM_OUTER, CONV_NUM_INNER, 24);

    Theta_R{1} = diag(v_r);
    Theta_T = diag(1i*nu_sign.*v_r);
    h_AP_RIS_UAV_true = cascadedUAV(Theta_T, h_RIS_UAV);
    P_AP_user = updatePower(Theta_R, h_AP_UAV, h_AP_RIS_UAV_true);

otherwise % 'starris' -- Algorithm 2 (idealized independent-phase upper bound)
    Theta_T = diag((1/sqrt(2))*ones(N,1));
    Theta_R{1} = diag((1/sqrt(2))*ones(N,1));

    % b_mi for GUEs: always built from the TRUE (perfectly known) GUE channels.
    b_mi = cell(1,K+1);
    for k=1:K
        bbb_mi = zeros(M,N);
        for m=1:M
            acc = zeros(1,N);
            for l=1:L
                acc = acc + sqrt(P_L_AP_RIS_GUE{k}(m,l)).*h_AP_RIS{l}(m,:)*diag(h_RIS_GUE{k}(l,:).');
            end
            bbb_mi(m,:) = acc;
        end
        b_mi{k} = bbb_mi;
    end
    % b_mi for the UAV: built from the ASSUMED (possibly imperfect) channel,
    % since the CPU can only configure the RIS using its location estimate.
    bbb_mi = zeros(M,N);
    for m=1:M
        acc = zeros(1,N);
        for l=1:L
            acc = acc + sqrt(P_L_AP_RIS_UAV{1}(m,l)).*h_AP_RIS{l}(m,:)*diag(h_RIS_UAV_est{1}(l,:).');
        end
        bbb_mi(m,:) = acc;
    end
    b_mi{K+1} = bbb_mi;

    h_AP_RIS_UAV_true = cascadedUAV(Theta_T, h_RIS_UAV);
    P_AP_user = updatePower(Theta_R, h_AP_UAV, h_AP_RIS_UAV_true);

    h_AP_user = [h_AP_GUE, h_AP_UAV_est];   % assumed channel drives the optimizer

    lambda_pen = lambda0;
    y = 0.5;
    SINR_K_o = 0; SINR_K_n = 0.5; gg=0;
    while abs(SINR_K_o-SINR_K_n) > 1e-3 && gg < Tm
        gg = gg+1;
        % --- inner Dinkelbach loop: update theta_t, then y ---
        y_old = y; y_new = 0; vv=0;
        while abs(y_new-y_old) > 1e-3 && vv < Tm
            vv = vv+1;
            y_old = y;
            [~,SINR_UAV_a,~] = SINRFunc_ISAC(P_L_AP_GUE,P_L_AP_UAV,K_fact_d_AP_GUE,M,K,L,h_AP_RIS_UAV_true, ...
                P_AP_user,h_AP_UAV,h_bar_AP_GUE,P_L_AP_RIS_GUE,P_L_AP_RIS_UAV,h_AP_RIS,Theta_R,Theta_T,K_fact_d, ...
                h_bar_RIS_GUE,h_RIS_GUE,h_RIS_UAV,noise_DL,0,K+1,N,U,h_AP_UAV_est,h_RIS_UAV_est);
            [SINR_GUE_vec,~,~] = SINRFunc_ISAC(P_L_AP_GUE,P_L_AP_UAV,K_fact_d_AP_GUE,M,K,L,h_AP_RIS_UAV_true, ...
                P_AP_user,h_AP_UAV,h_bar_AP_GUE,P_L_AP_RIS_GUE,P_L_AP_RIS_UAV,h_AP_RIS,Theta_R,Theta_T,K_fact_d, ...
                h_bar_RIS_GUE,h_RIS_GUE,h_RIS_UAV,noise_DL,1,K+1,N,U,h_AP_UAV_est,h_RIS_UAV_est);
            [~,~,~] = CovarianceFnc(P_L_AP_RIS_GUE,K_fact_d,h_AP_RIS,h_bar_RIS_GUE,Theta_R,h_AP_UAV, ...
                h_AP_RIS_UAV_true,P_L_AP_GUE,K_fact_d_AP_GUE,h_bar_AP_GUE,M,K,L,U);
            [~,~,Rmk_N] = CovarianceFnc(P_L_AP_RIS_GUE,K_fact_d,h_AP_RIS,h_bar_RIS_GUE,Theta_R,h_AP_UAV, ...
                h_AP_RIS_UAV_true,P_L_AP_GUE,K_fact_d_AP_GUE,h_bar_AP_GUE,M,K,L,U);

            [v_opt_t_n,~,~] = RIS_opt_ISAC_n(1,b_mi,Rmk_N,diag(Theta_T),diag(Theta_R{1}),P_AP_user,P_L_AP_GUE, ...
                K_fact_d_AP_GUE,M,K,L,h_AP_UAV_est,h_bar_AP_GUE,P_L_AP_RIS_GUE,Theta_T,Theta_R,K_fact_d, ...
                h_bar_RIS_GUE,noise_DL,N,U,h_AP_user,SINR_GUE_vec,h_AP_RIS,y,P_L_AP_RIS_UAV,h_RIS_UAV_est, ...
                Sth,lambda_pen);
            Theta_T = diag((1/sqrt(2))*exp(1j*v_opt_t_n(:)));

            h_AP_RIS_UAV_true = cascadedUAV(Theta_T, h_RIS_UAV);
            P_AP_user = updatePower(Theta_R, h_AP_UAV, h_AP_RIS_UAV_true);

            [~,SINR_UAV_a,y] = SINRFunc_ISAC(P_L_AP_GUE,P_L_AP_UAV,K_fact_d_AP_GUE,M,K,L,h_AP_RIS_UAV_true, ...
                P_AP_user,h_AP_UAV,h_bar_AP_GUE,P_L_AP_RIS_GUE,P_L_AP_RIS_UAV,h_AP_RIS,Theta_R,Theta_T,K_fact_d, ...
                h_bar_RIS_GUE,h_RIS_GUE,h_RIS_UAV,noise_DL,0,K+1,N,U,h_AP_UAV_est,h_RIS_UAV_est);
            y_new = y;
        end

        % --- update theta_r once per outer iteration ---
        [SINR_GUE_vec,~,~] = SINRFunc_ISAC(P_L_AP_GUE,P_L_AP_UAV,K_fact_d_AP_GUE,M,K,L,h_AP_RIS_UAV_true, ...
            P_AP_user,h_AP_UAV,h_bar_AP_GUE,P_L_AP_RIS_GUE,P_L_AP_RIS_UAV,h_AP_RIS,Theta_R,Theta_T,K_fact_d, ...
            h_bar_RIS_GUE,h_RIS_GUE,h_RIS_UAV,noise_DL,1,K+1,N,U,h_AP_UAV_est,h_RIS_UAV_est);
        [~,~,Rmk_N] = CovarianceFnc(P_L_AP_RIS_GUE,K_fact_d,h_AP_RIS,h_bar_RIS_GUE,Theta_R,h_AP_UAV, ...
            h_AP_RIS_UAV_true,P_L_AP_GUE,K_fact_d_AP_GUE,h_bar_AP_GUE,M,K,L,U);
        [~,v_opt_r_n,feasible] = RIS_opt_ISAC_n(0,b_mi,Rmk_N,diag(Theta_T),diag(Theta_R{1}),P_AP_user,P_L_AP_GUE, ...
            K_fact_d_AP_GUE,M,K,L,h_AP_UAV_est,h_bar_AP_GUE,P_L_AP_RIS_GUE,Theta_T,Theta_R,K_fact_d, ...
            h_bar_RIS_GUE,noise_DL,N,U,h_AP_user,SINR_GUE_vec,h_AP_RIS,y,P_L_AP_RIS_UAV,h_RIS_UAV_est, ...
            Sth,lambda_pen);
        Theta_R{1} = diag((1/sqrt(2))*exp(1j*v_opt_r_n(:)));
        if ~feasible, lambda_pen = lambda_pen*1.5; end

        h_AP_RIS_UAV_true = cascadedUAV(Theta_T, h_RIS_UAV);
        P_AP_user = updatePower(Theta_R, h_AP_UAV, h_AP_RIS_UAV_true);

        [~,SINR_UAV_a,y] = SINRFunc_ISAC(P_L_AP_GUE,P_L_AP_UAV,K_fact_d_AP_GUE,M,K,L,h_AP_RIS_UAV_true, ...
            P_AP_user,h_AP_UAV,h_bar_AP_GUE,P_L_AP_RIS_GUE,P_L_AP_RIS_UAV,h_AP_RIS,Theta_R,Theta_T,K_fact_d, ...
            h_bar_RIS_GUE,h_RIS_GUE,h_RIS_UAV,noise_DL,0,K+1,N,U,h_AP_UAV_est,h_RIS_UAV_est);
        SINR_K_o = SINR_K_n;
        SINR_K_n = SINR_UAV_a;
    end
end

% ---- final achieved SINR (true channel, assumed-channel mismatch term) ----
[~,SINR_UAV,~] = SINRFunc_ISAC(P_L_AP_GUE,P_L_AP_UAV,K_fact_d_AP_GUE,M,K,L,h_AP_RIS_UAV_true, ...
    P_AP_user,h_AP_UAV,h_bar_AP_GUE,P_L_AP_RIS_GUE,P_L_AP_RIS_UAV,h_AP_RIS,Theta_R,Theta_T,K_fact_d, ...
    h_bar_RIS_GUE,h_RIS_GUE,h_RIS_UAV,noise_DL,0,K+1,N,U,h_AP_UAV_est,h_RIS_UAV_est);

rate_UAV = log2(1+SINR_UAV);

end
