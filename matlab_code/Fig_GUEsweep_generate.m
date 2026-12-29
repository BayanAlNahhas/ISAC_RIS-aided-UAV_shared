%% Fig_GUEsweep_generate.m
% New figure: DL UAV achievable rate vs. number of GUEs K, showing how
% resource contention (shared AP transmit power, shared RIS reflection
% budget, and additional co-channel interference at the UAV) degrades UAV
% performance as more GUEs are served. Three schemes, matching Fig. 6/7's
% scheme set:
%   'starris' : STAR-RIS, idealized independent-phase design (Algorithm 3
%               upper bound), perfect UAV location.
%   'coupled' : STAR-RIS, coupled-phase design (Algorithm 2), perfect UAV
%               location.
%   'noRIS'   : no STAR-RIS benchmark.
% UAV location is assumed perfectly known throughout (theta_assumed =
% theta_true) so the figure isolates the GUE-contention effect from
% Phase-I sensing error, matching how Fig_convergence_alg2 isolated
% Algorithm 2's own convergence from sensing error.
%
% PERFORMANCE NOTE: uses runPhaseIITrial_fast.m (identical to
% runPhaseIITrial.m except the 'coupled' branch calls coupledCommOpt_conv
% instead of coupledCommOpt -- same production 4x2x24 iteration budget,
% verified numerically equivalent to within floating-point tie-breaking
% sensitivity, ~55x faster: coupledCommOpt.m's O(N^2*G) recompute-from-
% scratch cost made 'coupled' alone take ~26s/trial at N=80 regardless of
% K, which would have made this sweep (8 K-values x 30 trials) take
% roughly 1.7 hours for that curve alone).
%
% N=200 REGENERATION: bumped from N=80 to N=200 -- a diagnostic (8 trials
% at N=80/140/200, K=3/6) showed the STAR-RIS(coupled)-vs-no-RIS gap
% widening substantially with N (25%/20% at N=80 vs. 58%/69% at N=200),
% the same effect seen in Fig. 3/7 earlier in this project. ntrials
% dropped from 30 to 15 to keep runtime to ~1hr instead of ~1.9hr: at
% N=200 'starris' alone costs ~1.8+4.9*K sec/trial (vs. ~1.2+1.1*K at
% N=80), dominating total cost.
%
% Paired comparison: within each trial, all three schemes see the IDENTICAL
% random channel draw (GUE positions, Rayleigh fading, noise), via
% snapshotting/restoring the RNG state before each scheme's call --
% same pattern as Fig7_generate.m, needed so scheme differences aren't
% swamped by cross-trial channel variability.

clear; close all; rng(21);

M=30; U=1; L=1;
Mmr=40; Mmr1=10; Mmr2=4;
N=200; N1=10; N2=20;
f_c=1.9; squareLength=320;
B=20e6; noiseFigure=9;
noiseVariancedBm=-1*(-174+10*log10(B)+noiseFigure);
noise_DL=10^(-noiseVariancedBm/10);
P_Tm=200; P_T=10*log10(P_Tm);
pd = 1000;                 % mW per AP (30 dBm), reliable-detection operating point
Sth = 0.1; lambda0 = 1; Tm = 6;
ntrials = 15;               % Monte-Carlo trials per K (reduced from 30 -- see N=200 note above)

AP_x_positions=load('AP_x_positions.mat').AP_x_positions;
AP_y_positions=load('AP_y_positions.mat').AP_y_positions;
AP_z_position=ones(M,1).*15;
RIS_x_positions=0; RIS_y_positions=0; RIS_z_positions=25;
APr_x_position=load('APr_x_position.mat').APr_x_position;
APr_y_position=load('APr_y_position.mat').APr_y_position;
APr_z_position=22;

K_vec = [1,2,3,4,5,6,8,10];

rate_starris = zeros(1,numel(K_vec));
rate_coupled = zeros(1,numel(K_vec));
rate_noRIS   = zeros(1,numel(K_vec));

for ki = 1:numel(K_vec)
    K = K_vec(ki);
    rs_d = zeros(1,ntrials); rc_d = zeros(1,ntrials); rn_d = zeros(1,ntrials);
    for t = 1:ntrials
        theta_al = 13+7*rand();
        theta_az = 8+7*rand();
        trial_state = rng();

        rng(trial_state);
        rs_d(t) = runPhaseIITrial_fast('starris', theta_al,theta_az, theta_al,theta_az, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);

        rng(trial_state);
        rc_d(t) = runPhaseIITrial_fast('coupled', theta_al,theta_az, theta_al,theta_az, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);

        rng(trial_state);
        rn_d(t) = runPhaseIITrial_fast('noRIS', theta_al,theta_az, theta_al,theta_az, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);
    end
    rate_starris(ki) = mean(rs_d);
    rate_coupled(ki) = mean(rc_d);
    rate_noRIS(ki)   = mean(rn_d);
    printf('K=%d: starris=%.4f coupled=%.4f noRIS=%.4f bps/Hz\n', ...
        K, rate_starris(ki), rate_coupled(ki), rate_noRIS(ki));
end

save('Fig_GUEsweep_data.mat','K_vec','rate_starris','rate_coupled','rate_noRIS');

colors = [0.000 0.447 0.698;   % blue,   starris (ideal upper bound)
          0.902 0.624 0.000;   % orange, coupled
          0.000 0.620 0.451]; % green,  no RIS

figure('visible','off'); hold on; grid on;
plot(K_vec, rate_starris, '-o', 'LineWidth',1.6,'MarkerSize',7, ...
    'Color',colors(1,:), 'MarkerFaceColor',colors(1,:), 'DisplayName','STAR-RIS (ideal)');
plot(K_vec, rate_coupled, '-s', 'LineWidth',1.6,'MarkerSize',7, ...
    'Color',colors(2,:), 'MarkerFaceColor',colors(2,:), 'DisplayName','STAR-RIS (coupled)');
plot(K_vec, rate_noRIS,   '-^', 'LineWidth',1.6,'MarkerSize',7, ...
    'Color',colors(3,:), 'MarkerFaceColor',colors(3,:), 'DisplayName','no STAR-RIS');

xlabel('Number of GUEs K');
ylabel('DL UAV rate (bps/Hz)');
title('UAV Rate vs. GUE Load');
legend('Location','northeast'); xticks(K_vec);

print('Fig_GUEsweep.png','-dpng','-r150');
disp('Saved Fig_GUEsweep.png and Fig_GUEsweep_data.mat');
