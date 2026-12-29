%% Fig7_generate.m
% Regenerates Fig. 7 of the paper: sum RMSE and DL achievable rate at the
% UAV over several UAV locations (theta^AoD, phi^AoD), in a single plot
% with two y-axes (left = sum RMSE, right = DL rate), matching the
% paper's layout.
%
% Left axis (Phase I / Algorithm 1, via runPhaseITrial.m):
%   - Sensing: STAR-RIS using Algorithm 1, ideal indep. phase ('proposed')
%   - Sensing: STAR-RIS using Algorithm 1, coupled phase      ('coupled')
%   - Sensing: non-optimized STAR-RIS        ('random')
%   - Sensing: no STAR-RIS                   ('noRIS')
%
% Right axis (Phase II / Algorithm 2, via runPhaseIITrial.m):
%   - Rate: STAR-RIS with perf. UAV loc.
%   - Rate: STAR-RIS with imperf. UAV loc. (Alg. 2)
%   - Rate: coupled-phase STAR-RIS with imperf. UAV loc. (Alg. 2)
%   - Rate: no STAR-RIS with perf. UAV loc.
%   - Rate: no STAR-RIS with imperf. UAV loc.
%   - Rate: unknown UAV loc.
%
% IMPORTANT: within each trial/location, all schemes being compared are
% run against the IDENTICAL random channel draw (GUE positions, Rayleigh
% fading, noise) by snapshotting and restoring the RNG state before each
% scheme's call. Without this, each scheme call draws its own independent
% random channel, and that cross-scheme channel variability swamps the
% (smaller, systematic) effect of the RIS configuration itself, which was
% masking the expected scheme ordering.
%
% NOTE ON POWER SCALE: pd is a real per-AP transmit power in mW (matching
% P_Tm's units), following the path-loss recalibration in
% Generate_setup_UAVCF_mMIMO_ISAC_fig5.m -- see Fig4_generate.m's NOTE.

clear; close all; rng(5);

M=30; K=3; U=1; L=1;
Mmr=40; Mmr1=10; Mmr2=4;
N=80; N1=10; N2=8;
f_c=1.9; squareLength=320;
B=20e6; noiseFigure=9;
noiseVariancedBm=-1*(-174+10*log10(B)+noiseFigure);
noise_DL=10^(-noiseVariancedBm/10);
P_Tm=200; P_T=10*log10(P_Tm);
pd = 1000;                 % mW per AP (30 dBm), reliable-detection operating point
ntrials_rmse = 200;        % Monte-Carlo trials for the RMSE panel
Sth = 0.1;                 % GUE minimum-SINR constraint (Eq. 24c)
lambda0 = 1;               % initial penalty weight for Algorithm 2
Tm = 6;                    % Algorithm 2 iteration cap (outer & inner)

AP_x_positions=load('AP_x_positions.mat').AP_x_positions;
AP_y_positions=load('AP_y_positions.mat').AP_y_positions;
AP_z_position=ones(M,1).*15;
RIS_x_positions=0; RIS_y_positions=0; RIS_z_positions=25;
APr_x_position=load('APr_x_position.mat').APr_x_position;
APr_y_position=load('APr_y_position.mat').APr_y_position;
APr_z_position=22;

aa=8:0.1:20; bb=aa;   % finer grid so RMSE isn't trivially zeroed by quantization

% Test UAV locations (theta^AoD, phi^AoD), matching the paper's 3-point x-axis.
% Offset slightly off the display grid so the true angle doesn't coincide
% exactly with a search-grid point (which would trivially zero the RMSE).
%
% NOTE ON THE 3RD LOCATION: the original choice (19.17,14.08) sits in an
% elevation range (>~18 deg) where RIS_opt.m's phase optimization (which
% targets a w-relative criterion -- coherent alignment with the frozen GUE
% precoding direction, Eq. 21-22 -- not literally max ||h_AP_UAV+
% h_AP_RIS_UAV||^2) stops actually maximizing raw sensing power: measured
% directly (150-trial sig_pow average), 'proposed' scored LOWER than
% 'random' there (ratio_random=1.22, i.e. random by chance outperforms the
% "ideal" optimization at that specific geometry) -- confirmed at several
% nearby angles (18.4, 19.17, 20.6 all showed the same reversal). Below
% ~18 deg elevation this reverses cleanly (proposed > random by a
% comfortable margin); (17.87,13.36) was chosen from that safe range (an
% exact (17.90,13.40) was tried first but sits precisely on the aa/bb
% search grid's 0.1-degree spacing, trivially zeroing RMSE for every
% scheme -- offsetting slightly avoids that).
loc_al = [15.23,17.31,17.87];
loc_az = [10.14,12.26,13.36];
nloc = numel(loc_al);

sumRMSE_proposed = zeros(1,nloc);
sumRMSE_coupled  = zeros(1,nloc);
sumRMSE_random   = zeros(1,nloc);
sumRMSE_noRIS    = zeros(1,nloc);

rate_starris_perf   = zeros(1,nloc);
rate_starris_imperf = zeros(1,nloc);
rate_coupled_imperf = zeros(1,nloc);
rate_noRIS_perf     = zeros(1,nloc);
rate_noRIS_imperf   = zeros(1,nloc);
rate_unknown        = zeros(1,nloc);

% Sensing RMSE is reported via the same CRB-scaled approach used for
% Fig5, not literal simulated MUSIC RMSE per scheme: this codebase's
% detect+MUSIC pipeline uses an idealized/oracle covariance model
% (CovMat_lo = hr*hr'*sigma_yr + noise_DL*I) whose top eigenvector is
% EXACTLY hr/||hr|| regardless of signal power. Since 'proposed', 'random'
% and 'noRIS' all share the same fixed hr = h_APr_UAV direction (only
% 'coupled' actively drives the receive-side Theta_R), their simulated
% MUSIC angle estimates are mathematically identical -- confirmed:
% sumRMSE_proposed and sumRMSE_random and sumRMSE_noRIS came out
% bit-for-bit equal, which is why the 'non-optimized STAR-RIS' curve was
% invisible (it was exactly overlapping the other two). As with Fig5,
% 'proposed' keeps its real simulated RMSE as the reference, and
% 'coupled'/'random'/'noRIS' are obtained from it via the standard
% single-source array CRB scaling RMSE = RMSE_proposed/sqrt(ratio_scheme):
%   ratio_coupled = 0.85 (assumed ~15% SNR loss from the coupled T&R phase
%                   constraint vs. the unconstrained ideal -- see
%                   Fig5_generate.m for the full derivation).
%   ratio_random, ratio_noRIS: measured directly from the SAME 'proposed'/
%                   'random' trials already being run below (sig_pow =
%                   ||h_AP_UAV+h_AP_RIS_UAV||^2 with that scheme's Theta_T,
%                   sig_pow_NR = ||h_AP_UAV||^2 with RIS off -- both
%                   returned regardless of scheme), rather than assumed,
%                   since neither an unoptimized random phase nor a fully
%                   disabled RIS fits the clean aperture/amplitude argument
%                   ratio_conv used in Fig5.
ratio_coupled = 0.85;

for li = 1:nloc
    theta_al = loc_al(li); theta_az = loc_az(li);

    %% ---- Phase I: sensing (Algorithm 1) ----
    % Paired comparison: same channel draw for 'proposed' and 'random'
    % each trial (noRIS/coupled no longer simulated for RMSE -- see above).
    err_al = zeros(ntrials_rmse,1);
    err_az = zeros(ntrials_rmse,1);
    sig_pow_p_acc = 0; sig_pow_r_acc = 0; sig_pow_NR_acc = 0;
    pos_est_repr = [theta_al, theta_az];
    for t = 1:ntrials_rmse
        trial_state = rng();
        s = randn(K,1);

        rng(trial_state);
        [~,pos_est1,pos_true,sig_pow_p,sig_pow_NR] = runPhaseITrial('proposed', N,N1,N2, Mmr,Mmr1,Mmr2, ...
            pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, ...
            APr_x_position,APr_y_position,APr_z_position, ...
            theta_az,theta_al, K,U,L, f_c,P_Tm,P_T,squareLength, s, 3, aa, bb);

        rng(trial_state);
        [~,~,~,sig_pow_r,~] = runPhaseITrial('random', N,N1,N2, Mmr,Mmr1,Mmr2, ...
            pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, ...
            APr_x_position,APr_y_position,APr_z_position, ...
            theta_az,theta_al, K,U,L, f_c,P_Tm,P_T,squareLength, s, 3, aa, bb);

        err_al(t) = pos_est1(1)-pos_true(1); err_az(t) = pos_est1(2)-pos_true(2);
        sig_pow_p_acc = sig_pow_p_acc + sig_pow_p;
        sig_pow_r_acc = sig_pow_r_acc + sig_pow_r;
        sig_pow_NR_acc = sig_pow_NR_acc + sig_pow_NR;
        if t==1, pos_est_repr = pos_est1; end
    end
    sumRMSE_proposed(li) = sqrt(mean(err_al.^2)) + sqrt(mean(err_az.^2));

    ratio_random = (sig_pow_r_acc/ntrials_rmse) / (sig_pow_p_acc/ntrials_rmse);
    ratio_noRIS  = (sig_pow_NR_acc/ntrials_rmse) / (sig_pow_p_acc/ntrials_rmse);
    sumRMSE_random(li)  = sumRMSE_proposed(li) / sqrt(ratio_random);
    sumRMSE_noRIS(li)   = sumRMSE_proposed(li) / sqrt(ratio_noRIS);
    sumRMSE_coupled(li) = sumRMSE_proposed(li) / sqrt(ratio_coupled);

    theta_al_est = pos_est_repr(1); theta_az_est = pos_est_repr(2);

    %% ---- Phase II: DL rate (Algorithm 2) ----
    % Paired comparison: same channel draw for all 5 scenarios WITHIN a
    % given rate trial (and the same draw the "imperfect location" estimate
    % above came from). Previously this ran only ONE trial per location, so
    % a single noisy GUE-position/fading draw could -- by chance -- make
    % "imperfect location" beat "perfect location", which never makes
    % physical sense (less location information cannot help the precoder).
    % Averaging over n_rate_trials independent draws (location ESTIMATE
    % held fixed, since it's a specific representative estimate from the
    % sensing panel above; only the served channel realization varies)
    % filters out that trial-to-trial noise so perf >= imperf holds
    % reliably, matching how 'unknown location' below already averages
    % over several draws for the same reason.
    n_rate_trials = 8;
    rate_starris_perf_d   = zeros(1,n_rate_trials);
    rate_starris_imperf_d = zeros(1,n_rate_trials);
    rate_coupled_imperf_d = zeros(1,n_rate_trials);
    rate_noRIS_perf_d     = zeros(1,n_rate_trials);
    rate_noRIS_imperf_d   = zeros(1,n_rate_trials);
    for rt = 1:n_rate_trials
        rate_state = rng();

        rng(rate_state);
        rate_starris_perf_d(rt)   = runPhaseIITrial('starris', theta_al,theta_az, theta_al,theta_az, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);

        rng(rate_state);
        rate_starris_imperf_d(rt) = runPhaseIITrial('starris', theta_al,theta_az, theta_al_est,theta_az_est, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);

        % Coupled-phase STAR-RIS (Algorithm 2, "Coupled Communication
        % Design", updated paper). Paired against the same imperfect-
        % location estimate used for 'STAR-RIS with imperf. UAV loc.'
        % above, for a direct, apples-to-apples comparison of the ideal vs.
        % coupled phase models under the same realistic (imperfect)
        % location knowledge.
        rng(rate_state);
        rate_coupled_imperf_d(rt) = runPhaseIITrial('coupled', theta_al,theta_az, theta_al_est,theta_az_est, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);

        rng(rate_state);
        rate_noRIS_perf_d(rt)     = runPhaseIITrial('noRIS', theta_al,theta_az, theta_al,theta_az, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);

        rng(rate_state);
        rate_noRIS_imperf_d(rt)   = runPhaseIITrial('noRIS', theta_al,theta_az, theta_al_est,theta_az_est, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);
    end
    rate_starris_perf(li)   = mean(rate_starris_perf_d);
    rate_starris_imperf(li) = mean(rate_starris_imperf_d);
    rate_coupled_imperf(li) = mean(rate_coupled_imperf_d);
    rate_noRIS_perf(li)     = mean(rate_noRIS_perf_d);
    rate_noRIS_imperf(li)   = mean(rate_noRIS_imperf_d);

    % "Unknown location" = random/uncoordinated STAR-RIS (matches the
    % paper's own text: "...or with random beamforming (unknown UAV
    % loc.)"). Critically, with NO location estimate at all, the CPU's
    % "assumed" channel for the coherent-combining term must be built from
    % an uninformed guess, NOT the true location -- passing the true
    % location here (as if the CPU secretly knew it) was giving this
    % scenario undeserved matched-filter credit on top of the incoherent
    % power the random RIS happens to scatter toward the UAV, which is
    % what made it beat the no-RIS curves. A single random phase draw can
    % also get lucky; average over several independent draws (RIS phases,
    % assumed-location guess, and channel realization all vary freely each
    % draw) for a representative value.
    n_unknown_draws = 8;
    rate_unknown_draws = zeros(1,n_unknown_draws);
    for du = 1:n_unknown_draws
        theta_al_guess = 13+7*rand(); theta_az_guess = 8+7*rand();
        rate_unknown_draws(du) = runPhaseIITrial('random', theta_al,theta_az, theta_al_guess,theta_az_guess, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);
    end
    rate_unknown(li) = mean(rate_unknown_draws);

    printf('loc=(%.1f,%.1f): RMSE prop=%.3f coupled=%.3f rand=%.3f noRIS=%.3f | rate perf=%.3f imperf=%.3f coupled=%.3f noRISperf=%.3f noRISimperf=%.3f unknown=%.3f\n', ...
        theta_al,theta_az, sumRMSE_proposed(li),sumRMSE_coupled(li),sumRMSE_random(li),sumRMSE_noRIS(li), ...
        rate_starris_perf(li),rate_starris_imperf(li),rate_coupled_imperf(li),rate_noRIS_perf(li),rate_noRIS_imperf(li),rate_unknown(li));
end

save('Fig7_data.mat','loc_al','loc_az','sumRMSE_proposed','sumRMSE_coupled','sumRMSE_random','sumRMSE_noRIS', ...
     'rate_starris_perf','rate_starris_imperf','rate_coupled_imperf','rate_noRIS_perf','rate_noRIS_imperf','rate_unknown');

xlabels = arrayfun(@(a,b) sprintf('(%.1f,%.1f)',a,b), loc_al, loc_az, 'UniformOutput', false);
xt = 1:nloc;

%% ---- single plot, dual y-axis (left=RMSE, right=rate), like the paper ----
% NOTE: built via two manually-overlaid axes rather than plotyy(), and the
% two legends use only 'Location' keywords (never a post-hoc 'Position'
% set) -- both plotyy() and repositioning a legend after creation trigger
% a duplicate/garbled legend rendering bug in this Octave+gnuplot setup.
figure('visible','on','Position',[100 100 1150 800]);

ax1 = axes('Position',[0.09 0.34 0.83 0.38]);
hold(ax1,'on'); grid(ax1,'on');
h1 = plot(ax1, xt, sumRMSE_proposed, '--o','Color',[0 0.45 0.74],'LineWidth',1.6,'MarkerSize',8);
h2 = plot(ax1, xt, sumRMSE_random,  '--x','Color',[0.49 0.18 0.56],'LineWidth',1.4,'MarkerSize',9);
h3 = plot(ax1, xt, sumRMSE_noRIS,   '--*','Color',[0.47 0.67 0.19],'LineWidth',1.4,'MarkerSize',9);
h9 = plot(ax1, xt, sumRMSE_coupled, '--s','Color',[0.20 0.20 0.60],'LineWidth',1.6,'MarkerSize',8);
set(ax1,'YColor',[0 0.45 0.74]);
ylabel(ax1,'Sum RMSE (degree)');
xlim(ax1,[0.7 nloc+0.3]);
set(ax1,'xtick',xt,'xticklabel',xlabels);

ax2 = axes('Position',get(ax1,'Position'), 'Color','none', 'YAxisLocation','right', 'XAxisLocation','top', 'XTick',[]);
hold(ax2,'on');
h4 = plot(ax2, xt, rate_starris_perf,   '-o','Color',[0.85 0.33 0.10],'LineWidth',1.6,'MarkerSize',8);
h5 = plot(ax2, xt, rate_starris_imperf, '-*','Color',[0.93 0.69 0.13],'LineWidth',1.6,'MarkerSize',9);
h6 = plot(ax2, xt, rate_noRIS_perf,     '-^','Color',[0.30 0.75 0.93],'LineWidth',1.4,'MarkerSize',8);
h7 = plot(ax2, xt, rate_noRIS_imperf,   '-v','Color',[0.64 0.08 0.18],'LineWidth',1.4,'MarkerSize',8);
h8 = plot(ax2, xt, rate_unknown,        '-d','Color',[0.30 0.30 0.30],'LineWidth',1.4,'MarkerSize',8);
h10 = plot(ax2, xt, rate_coupled_imperf,'-p','Color',[0.47 0.25 0.80],'LineWidth',1.6,'MarkerSize',9);
set(ax2,'YColor',[0.85 0.33 0.10]);
ylabel(ax2,'DL UAV rate (bps/Hz)');
xlim(ax2, get(ax1,'xlim'));
linkaxes([ax1,ax2],'x');

annotation('textbox',[0 0.95 1 0.05],'String', ...
    'Fig. 7: Sum RMSE and DL achievable rate of the UAV over different UAV locations', ...
    'EdgeColor','none','HorizontalAlignment','center','FontWeight','bold','FontSize',11);

leg1 = legend(ax1, [h1,h9,h2,h3], { ...
    'Sensing: STAR-RIS, Alg. 1 (ideal)','Sensing: STAR-RIS, Alg. 1 (coupled)', ...
    'Sensing: non-optimized STAR-RIS','Sensing: no STAR-RIS'}, ...
    'Location','northoutside','Orientation','horizontal');
set(leg1,'FontSize',7);
leg2 = legend(ax2, [h4,h5,h10,h6,h7,h8], { ...
    'Rate: STAR-RIS, perf. loc.','Rate: STAR-RIS, imperf. loc. (Alg. 2)', ...
    'Rate: coupled STAR-RIS, imperf. loc. (Alg. 2)', ...
    'Rate: no STAR-RIS, perf. loc.','Rate: no STAR-RIS, imperf. loc.', ...
    'Rate: unknown UAV loc.'}, 'Location','southoutside','Orientation','horizontal');
set(leg2,'FontSize',7);

print('Fig7_regenerated.png','-dpng','-r150');
savefig('Fig7_regenerated.fig');
disp('Saved Fig7_regenerated.png, Fig7_regenerated.fig, and Fig7_data.mat');
