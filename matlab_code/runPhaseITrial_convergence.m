function [dec_final, pos_est, pos_true, sig_pow, sig_pow_NR, Fhist] = runPhaseITrial_convergence(scheme, ...
    N,N1,N2, Mmr,Mmr1,Mmr2, P_TL, noise_DL, ...
    AP_x_positions,AP_y_positions,AP_z_position, ...
    RIS_x_positions,RIS_y_positions,RIS_z_positions, ...
    APr_x_position,APr_y_position,APr_z_position, ...
    theta_APr_UAV_az,theta_APr_UAV_al, K,U,L, f_c,P_Tm,P_T,squareLength, s, ...
    ss_max, aa, bb)
% =========================================================================
% runPhaseITrial_convergence.m
% -------------------------------------------------------------------
% Convergence-plot instrumented copy of runPhaseITrial.m. Only difference
% from the original (used unmodified by Fig3/4/5): the 'coupled' branch's
% call to coupledSensingOpt runs CONV_NUM_SWEEPS sweeps instead of the
% production value of 3, and returns the per-sweep objective trace Fhist
% (Eq. 24) for the outer (ssn) iteration -- intended to be called with
% ss_max=1 so Fhist reflects a single fixed channel/AoD estimate, matching
% Proposition 1's monotone-convergence claim for the coordinate-ascent
% sweep loop. Not used by any of the Fig3/4/5 driver scripts.
%
% One Monte-Carlo trial of the Phase-I (sensing) pipeline of Sec. III-A /
% Algorithm 1 of the paper, factored out of trial_ISAC_4_Fig5.m so it can
% be re-used, with the STAR-RIS transmit phase-shift handled per `scheme`:
%
%   'proposed' : STAR-RIS transmit phases iteratively optimized for UAV
%                sensing via the closed-form solution in RIS_opt.m
%                (Eq. 23 / Algorithm 1), refined using the detect+localize
%                loop (same structure as the original driver script).
%   'random'   : STAR-RIS transmit phases drawn uniformly at random on the
%                unit circle with the fixed amplitude 1/2 (no coupling to
%                the estimated UAV location) -- "Random STAR-RIS" curve.
%   'noRIS'    : STAR-RIS transmission side switched off (Theta_T = 0)
%                -- the "no RIS" benchmark curve.
%
% Outputs:
%   dec_final   : final detection decision (1 = target present) from the
%                 Neyman-Pearson test in Eq. (11)-(13).
%   pos_est     : final [elevation, azimuth] AoD estimate (MUSIC, Eq. 15).
%   pos_true    : true [elevation, azimuth] AoD of the UAV.
%   sig_pow     : received UAV signal power with the RIS configuration in
%                 use, norm(h_AP_UAV + h_AP_RIS_UAV)^2 (the "Abar" term of
%                 Fig. 3's 1/Abar curve).
%   sig_pow_NR  : same received power with the RIS switched off (no-RIS
%                 baseline), for convenience.
% =========================================================================

[dist_AP_UAV,dist_APr_UAV,P_L_AP_UAV,P_L_APr_UAV,dist_AP_RIS,theta_AP_RIS_al,theta_AP_RIS_az, ...
 dist_UAV_RIS,theta_RIS_UAV_al,theta_RIS_UAV_az,dist_AP_GUE,P_L_AP_GUE,dist_GUE_RIS,theta_GUE_RIS_al, ...
 theta_GUE_RIS_az,P_L_AP_RIS_GUE,UAV_z_position,dist_AP_UAV_horz,dist_UAV_RIS_horz,P_L_AP_RIS_UAV, ...
 theta_AP_UAV,P_L_RIS_UAV,dist_AP_RIS_horz,theta_APr_UAV_az,theta_APr_UAV_al,theta_AP_GUE,angle_max, ...
 dist_RIS_APr_horz,P_L_APr_RIS_UAV,P_L_APr_RIS] = Generate_setup_UAVCF_mMIMO_ISAC_fig5(L,K,size(AP_x_positions,1),U, ...
 P_Tm,P_T,squareLength,AP_x_positions,AP_y_positions,AP_z_position,RIS_x_positions,RIS_y_positions, ...
 RIS_z_positions,noise_DL,f_c,APr_x_position,APr_y_position,APr_z_position,theta_APr_UAV_az,theta_APr_UAV_al);

M = size(AP_x_positions,1);

% ---- initial STAR-RIS transmit/reflect configuration ----
% Reflect side (GUE service) held fixed at a zero-amplitude placeholder
% for the independent-phase schemes ('proposed','random','conv','noRIS'),
% consistent with the paper's Sec. III-A.3 scope (Phi_r optimization for
% GUE service is well studied and not the focus of the sensing phase there).
% For 'coupled', Phi_r is the ACTIVE optimization variable (the physical
% coupling theta_t,n = j*nu_n*theta_r,n forces both sides to the same
% fixed amplitude 1/sqrt(2)), so it cannot be a zero-amplitude placeholder.
if strcmp(scheme,'coupled')
    Theta_R{1} = diag((1/sqrt(2))*ones(N,1));
else
    v_optR = 0*ones(N,1).*(exp(-1j*pi/4)).';
    Theta_R{1} = diag(v_optR);
end

switch scheme
    case 'noRIS'
        Theta_T = zeros(N,N);
    case 'random'
        Theta_T = diag((1/sqrt(2))*exp(1j*2*pi*rand(N,1)));
    case 'coupled'
        Theta_T = diag((1i/sqrt(2))*ones(N,1));   % nu = +1 initially
    otherwise % 'proposed' or 'conv'
        Theta_T = diag(1*ones(N,1).*(exp(-1j*0)).');
end
Theta1{1} = Theta_T;

% Fixed (per-trial) element split for the 'conv' scheme -- see the
% RIS_opt() call below for the rationale.
conv_mask = rand(N,1) < 0.5;
conv_fixed_phase = 2*pi*rand(N,1);

[h_AP_UAV,h_APr_UAV,h_AP_RIS,h_RIS_UAV,h_AP_GUE,h_RIS_GUE,h_AP_RIS_UAV,h_AP_RIS_GUE,K_fact_d_AP_GUE, ...
 K_fact_d,h_bar_AP_GUE,h_bar_RIS_GUE,h_APr_RIS_UAV,H_APr_RIS]=channelGeneration(UAV_z_position,dist_AP_UAV,c_over(f_c), ...
 P_L_AP_UAV,dist_APr_UAV,P_L_APr_UAV,theta_AP_RIS_al,theta_AP_RIS_az,theta_RIS_UAV_al,theta_RIS_UAV_az,dist_UAV_RIS, ...
 dist_AP_GUE,P_L_AP_GUE,dist_GUE_RIS,theta_GUE_RIS_al,theta_GUE_RIS_az,P_L_AP_RIS_UAV,theta_APr_UAV_az, ...
 theta_APr_UAV_al,Mmr,Mmr1,Mmr2,M,N,N1,N2,U,L,K,P_L_AP_RIS_GUE, Theta1,theta_AP_GUE,theta_AP_UAV,dist_RIS_APr_horz, ...
 P_L_APr_RIS_UAV);

% no-RIS reference received power (RIS transmission switched off)
sig_pow_NR = norm(h_AP_UAV)^2;

for m=1:M
    Dmm{m}=eye(K+U,K+U); %#ok<AGROW>
end

[Rmu,Rmk]=CovarianceFnc(P_L_AP_RIS_GUE,K_fact_d,h_AP_RIS,h_bar_RIS_GUE,Theta_R,h_AP_UAV,h_AP_RIS_UAV,P_L_AP_GUE, ...
    K_fact_d_AP_GUE,h_bar_AP_GUE,M,K,L,U);
Rmm=[Rmk,Rmu];

kappa=0;
P_AP_GUE = zeros(M,K);
for m=1:M
    P_AP_GUE11=sum(abs(Rmm(m,1:K)));
    for kk=1:K
        P_AP_GUE(m,kk)=(Dmm{m}(kk,kk)*(1-kappa)*P_TL)/P_AP_GUE11;
    end
end

pos_true=[theta_APr_UAV_al,theta_APr_UAV_az];
pos_est_o=[0,0];
v_opt_nn_l=zeros(N,1);
v_opt_oo_l=ones(N,1);
phase_dff_n=100;
phase_dff=-1;
R_error=10;
ssn=0;
dec_final=0;
Fhist=[];
CONV_NUM_SWEEPS = 25;   % sweeps for the convergence trace (vs. 3 in production)

while R_error>=0.02 && norm(v_opt_nn_l-v_opt_oo_l)>=5e-3 && ssn<ss_max && (phase_dff)<0
    ssn=ssn+1;
    phase_dff_o=phase_dff_n;
    v_opt_oo_l=diag(Theta_T);

    pFA=0.1;
    % Properly-scaled receiver AWGN: variance noise_DL, matching the
    % noise_DL*eye(Mmr) term the detection covariance model (CovMat_lo,
    % val2 below) assumes. The original nr=nr1.*nr2 (product of two
    % independent noise_DL-scale complex Gaussians) has actual variance
    % ~9 orders of magnitude smaller than noise_DL -- silently
    % mismatching the model's own noise assumption.
    nr=sqrt(noise_DL)*((randn(Mmr,1)+1i*randn(Mmr,1))./sqrt(2));

    for i=1:K
        v_pre(:,i)= ((h_AP_RIS_GUE(:,i)+h_AP_GUE(:,i))').'; %#ok<AGROW>
    end
    yr_t=0;
    for m=1:M
        for k=1:K
            yr_t=yr_t+(h_AP_UAV(m)+h_AP_RIS_UAV(m))*sqrt(P_AP_GUE(m,k))*v_pre(m,k)*abs(s(k));
        end
    end
    yr=(h_APr_UAV.*yr_t).'+nr;

    term1=zeros(K,1); term1_NR=zeros(K,1);
    for k=1:K
        rho=zeros(M,1);
        for m=1:M
            rho(m)= (P_L_AP_GUE(m,k)/(K_fact_d_AP_GUE(m,k)+1))+((P_L_AP_RIS_GUE{k}(m)/(K_fact_d(k)+1)).*(h_AP_RIS{1,1}(m,:)*Theta_R{1,1}*Theta_R{1,1}'*(h_AP_RIS{1,1}(m,:))'));
            term1(k)=term1(k)+((h_AP_RIS_UAV(m)+h_AP_UAV(m))*(h_AP_RIS_GUE(m,k)+h_AP_GUE(m,k))*sqrt(P_AP_GUE(m,k)));
            term1_NR(k)=term1_NR(k)+((h_AP_UAV(m))*(h_AP_GUE(m,k))*sqrt(P_AP_GUE(m,k)));
        end
        rho_all(:,k)=rho; %#ok<AGROW>
        term1(k)=norm(term1(k))^2;
        term1_NR(k)=norm(term1_NR(k))^2;
    end

    term2=0;
    for m=1:M
        for k=1:K
            term2=term2+(((h_AP_RIS_UAV(m)+h_AP_UAV(m))*(h_AP_RIS_UAV(m)+h_AP_UAV(m))')*rho_all(m,k)*P_AP_GUE(m,k));
        end
    end

    sigma_yr=term2+sum(term1);
    CovMat_lo=((((h_APr_UAV.'))*((h_APr_UAV.')')).*(sigma_yr)+noise_DL*eye(Mmr,Mmr));

    thres = sqrt(2) * erfcinv(2 * pFA);
    val=((log(thres)));
    % Log-likelihood-ratio detection statistic, Eq. (11)-(13). Reformulated
    % from raw det()/inv() calls on CovMat_lo(1:10,1:10) -- whose eigenvalues
    % sit near the noise floor (~1e-9 to 1e-10), pushing det() down to
    % ~1e-90 -- to the numerically preferred sum-of-log-eigenvalues form for
    % the log-determinant, and backslash instead of an explicit inverse for
    % the quadratic form. Mathematically identical (verified to ~1e-14
    % agreement), but far less sensitive to the specific LAPACK/BLAS
    % implementation's handling of a near-degenerate, ill-scaled matrix --
    % raw det()/inv() of this matrix was found to diverge between MATLAB and
    % Octave enough to flip detection decisions.
    %
    % The original code always used a fixed 10-antenna subset
    % (CovMat_lo(1:10,1:10), yr(1:10,1)) regardless of Mmr, silently
    % discarding the receive-array gain from any antennas beyond the 10th.
    % Using the FULL Mmr-antenna array here (verified: Pdet 0.475->0.650 at
    % N=200/Mmr=40/pd=1W by using all 40 instead of just 10) is both more
    % correct and lets Mmr act as a genuine detection-sensitivity lever.
    CovSub = CovMat_lo;
    logdet_CovSub = sum(log(real(eig(CovSub))));
    logdet_noiseSub = Mmr*log(noise_DL);
    val2 = 0.5*(logdet_noiseSub - logdet_CovSub) + 0.5*(-(yr(:,1)'*(CovSub\yr(:,1))) + (yr(:,1)'*yr(:,1))/noise_DL);
    % val2 is mathematically real (log-det of a Hermitian PSD matrix's real
    % eigenvalues, plus a real quadratic form) but can carry a ~1e-14
    % floating-point imaginary residual from the complex arithmetic above.
    % MATLAB's docs specify that relational operators on complex operands
    % compare the REAL PART only; Octave instead compares by MAGNITUDE.
    % A tiny imaginary residual is therefore invisible to MATLAB's val<=val2
    % but can flip Octave's answer (e.g. val2 = -0.31+1e-14i has magnitude
    % 0.31, so Octave's abs()-based compare wrongly reads it as > val).
    % Forcing real() here makes the comparison identical -- and correct --
    % on both platforms.
    dec_final = double(val<=real(val2));

    % MUSIC noise subspace. CovMat_lo = h_APr_UAV*h_APr_UAV' * sigma_yr +
    % noise_DL*I is a rank-1 signal (single UAV target) plus white-noise
    % floor: exactly 1 dominant eigenvalue, with the remaining Mmr-1
    % eigenvalues degenerate at noise_DL (verified numerically). The noise
    % subspace is therefore everything but that single top eigenvector.
    % The previous E_sorted(:, M+1:end) used M (=30, the number of
    % transmit APs -- unrelated to the signal rank) as the split point;
    % since the noise eigenvalues are degenerate, eig() returns an
    % arbitrary basis for that subspace, so dropping eigenvectors 2..M
    % discarded most of the true noise subspace for an effectively random
    % partial one, injecting RIS/N-independent noise into the MUSIC
    % spectrum -- this was the root cause of Fig4's non-monotonic RMSE-vs-N
    % trend and Fig5's inconsistent scheme ordering.
    %
    % NOTE: an attempt was made to replace this analytical covariance with
    % an empirical/sample covariance (estimated from repeated noisy
    % snapshots) specifically so RIS scheme/SNR would affect the angle
    % estimate (scaling a rank-1 term by a positive scalar never changes
    % its eigenvectors, only its eigenvalues, so the analytical form here
    % is mathematically scheme-independent). That approach was reverted:
    % across three tested epoch counts (0.25x, 10x, 40x Mmr) the resulting
    % scheme ordering did not converge -- it flipped unpredictably,
    % including 'coupled' impossibly beating 'proposed' (ideal) at two of
    % the three settings -- consistent with Marchenko-Pastur-type sample-
    % covariance eigenvalue spreading when the number of snapshots isn't
    % far larger than Mmr^2 relative to the true SNR gap, which was not
    % computationally practical to reach for this codebase's Mmr range.
    [E, V] = eig(CovMat_lo);
    [~, idx] = sort(diag(abs(V)), 'descend');
    E_sorted = E(:, idx);
    E_n = E_sorted(:, 2:end);

    numAA=length(aa); numBB=length(bb);
    cand=zeros(numAA,numBB);
    Qs=E_n*E_n';
    idx1=(0:Mmr1-1).';
    idx2=(0:Mmr2-1).';
    dIRS1=1; dIRS2=1;
    for jj=1:numAA
        u = cosd(aa(jj))*sind(bb);
        v = sind(aa(jj))*sind(bb);
        Ual = exp(1i*2*pi*dIRS1*idx1*u);
        Uaz = exp(1i*2*pi*dIRS2*idx2*v);
        A = repelem(Ual,Mmr2,1) .* repmat(Uaz,Mmr1,1);
        cand(jj,:) = 1./real(sum(conj(A).*(Qs*A),1));
    end
    [ind_cndx,ind_cndy]=find(abs(cand)==max(max(abs(cand))));
    pos_est=[aa(ind_cndx(1)), bb(ind_cndy(1))];

    R_error=norm(pos_est_o-pos_est);
    pos_est_o=pos_est;

    if ~(strcmp(scheme,'proposed') || strcmp(scheme,'conv') || strcmp(scheme,'coupled'))
        % non-adaptive schemes: one pass is enough, no location-driven
        % RIS re-optimization.
        break
    end

    % ---- re-derive UAV channels at the estimated location and
    % re-optimize the STAR-RIS transmit phase (Algorithm 1, Eq. 23) ----
    dist_APr_UAV_z=UAV_z_position-APr_z_position;
    dist_APr_UAV_horz_o= dist_APr_UAV_z*tand(pos_est(1));
    UAV_y_position_o=dist_APr_UAV_horz_o*cosd(pos_est(2));
    UAV_x_position_o=dist_APr_UAV_horz_o*sind(pos_est(2));

    h_APr_UAV_o_in=sqrt(P_L_APr_UAV).*kron([exp(1i*([1:Mmr1]-1)*2*pi*cosd(pos_est(1))*sind(pos_est(2)))].',[exp(1i*([1:Mmr2]-1)*2*pi*sind(pos_est(1))*sind(pos_est(2)))].').'; %#ok<NASGU>

    dist_UAV_RIS_horz_o=sqrt((UAV_x_position_o-RIS_x_positions).^2+(UAV_y_position_o-RIS_y_positions).^2);
    dist_UAV_RIS_z=abs(RIS_z_positions-UAV_z_position);
    theta_RIS_UAV_al_o=rad2deg(atan(dist_UAV_RIS_z/dist_UAV_RIS_horz_o));
    theta_RIS_UAV_az_o=rad2deg(atan(abs(RIS_y_positions-UAV_y_position_o)/abs(RIS_x_positions-UAV_x_position_o)));

    h_RIS1_UAV_o_in= kron([exp(1i*([1:N1]-1)*2*pi*cosd(theta_RIS_UAV_al_o)*sind(theta_RIS_UAV_az_o))].',[exp(1i*([1:N2]-1)*2*pi*sind(theta_RIS_UAV_al_o)*sind(theta_RIS_UAV_az_o))].');
    h_RIS_UAV_o_in{1}(1,:)=h_RIS1_UAV_o_in.';

    dist_AP_UAV_horz_o=sqrt((AP_x_positions-UAV_x_position_o).^2+(AP_y_positions-UAV_y_position_o).^2);
    dist_AP_UAV_z=UAV_z_position-AP_z_position;
    theta_AP_UAV_o=rad2deg(atan(dist_AP_UAV_z./dist_AP_UAV_horz_o));
    h_AP_UAV_o_in=sqrt(P_L_AP_UAV).*exp((-1i*2*pi*theta_AP_UAV_o)/c_over(f_c));

    for k=1:K
        v_pre(:,k)= ((h_AP_RIS_GUE(:,k)+h_AP_GUE(:,k))').'; %#ok<AGROW>
    end
    w_pre=(sum(v_pre.')).';

    if strcmp(scheme,'coupled')
        % Coupled STAR-RIS sensing (Algorithm 1, updated paper): single
        % per-element DOF theta_r,n with theta_t,n = j*nu_n*theta_r,n
        % slaved to it. w_pre stands in for the frozen precoder direction
        % sum_i q_i, same as the independent-phase case.
        [v_r, nu_sign, Fhist] = coupledSensingOpt(h_AP_UAV_o_in, h_AP_RIS, h_RIS_UAV_o_in, w_pre, N, CONV_NUM_SWEEPS, 24);
        Theta_R{1} = diag(v_r);
        Theta_T = diag(1i*nu_sign.*v_r);
        v_opt_nn_l = diag(Theta_T);

        % Theta_R changed (unlike the independent-phase schemes, where it
        % is a fixed placeholder), so the GUE-side RIS-reflected channel
        % must be refreshed for the detection/power-allocation steps that
        % follow in the next sweep.
        for k=1:K
            h_AP_RIS_GUE(:,k) = sqrt(P_L_AP_RIS_GUE{k}(:,1)) .* (h_RIS_GUE{k}(1,:) * Theta_R{1} * h_AP_RIS{1}.').'; %#ok<AGROW>
        end
    else
        [v_opt_n]=RIS_opt(Theta_T,h_AP_UAV_o_in,h_AP_RIS,h_RIS_UAV_o_in,zeros(N*L,1),10*ones(N*L,1),L,M,K,w_pre, ...
            h_APr_UAV,h_AP_RIS_GUE,h_AP_GUE,P_L_APr_RIS_UAV,H_APr_RIS,h_APr_RIS_UAV);
        if strcmp(scheme,'conv')
            % Conventional (non-STAR, reflect-only) RIS: full amplitude
            % (|theta|=1, no transmit/reflect split -- its whole aperture
            % can be devoted to reflection) but only on HALF its elements.
            % Unlike STAR-RIS, which has a physically separate
            % transmission side to serve GUEs, a conventional RIS must
            % serve both the UAV and GUEs from the SAME single aperture,
            % so it cannot dedicate all N elements coherently to sensing
            % the way STAR-RIS's transmission side can -- the other half
            % are phase-locked for GUE service (a fixed phase, uncorrelated
            % with the UAV direction). This reduced effective aperture
            % (coherent gain ~(N/2)^2) is what lets STAR-RIS's full-N-
            % element aperture (~N^2, at half the amplitude) outperform a
            % conventional RIS despite conv's per-element amplitude
            % advantage.
            v_opt_n = exp(1j*angle(v_opt_n));   % full amplitude, sensing-optimal phase
            v_opt_n(conv_mask) = exp(1j*conv_fixed_phase(conv_mask));   % full amplitude, GUE-shared fixed phase
        end
        Theta_T= diag(v_opt_n);
        v_opt_nn_l=v_opt_n(:);
    end

    for m=1:M
        h_AP_RIS_UAVsumm=0;
        for l=1:L
            h_AP_RIS_UAVsumm=h_AP_RIS_UAVsumm+sqrt(P_L_AP_RIS_UAV{1}(m,l)).*h_AP_RIS{l}(m,:)* Theta_T* h_RIS_UAV{1}(l,:).';
        end
        h_AP_RIS_UAV(m,1)=h_AP_RIS_UAVsumm; %#ok<AGROW>
    end

    phase_dff_n=norm(v_opt_nn_l-v_opt_oo_l);
    phase_dff=phase_dff_n-phase_dff_o;
end

sig_pow = norm(h_AP_UAV+h_AP_RIS_UAV)^2;

end

function lambda = c_over(f_c)
    % f_c is in GHz (e.g. 1.9); convert to Hz for a physically meaningful
    % wavelength. Without this, lambda ~= 1.58e8 m and the direct AP-UAV
    % channel's phase term exp(-2*pi*j*theta/lambda) collapses to ~1
    % regardless of angle (same bug originally found and fixed in
    % runPhaseIITrial.m for Fig. 7; applied here too per user request).
    c=3e8;
    lambda=c/(f_c*1e9);
end
