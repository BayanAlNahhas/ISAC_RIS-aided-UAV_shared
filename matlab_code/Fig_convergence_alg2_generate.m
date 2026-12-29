%% Fig_convergence_alg2_generate.m
% Convergence plot for Algorithm 2 (Coupled Alternating Optimization
% Algorithm, Phase II, paper p.9), coupled STAR-RIS communication design
% (coupledCommOpt.m / coupledCommOpt_conv.m).
%
% Algorithm 2 nests two loops: an outer Dinkelbach loop (index g, updating
% the auxiliary variable y) around an inner block-coordinate-ascent sweep
% over the RIS reflection phases {theta_r,n} and signs {nu_n} (Eq. 33/35).
% This figure isolates the INNER loop, matching Proposition 2's claim
% ("Since (33) returns the exact per-element optimum, each update is
% non-decreasing; hence for fixed y the inner block coordinate ascent is
% monotone"): y is fixed at its initial value (a single outer iteration,
% CONV_NUM_OUTER=1) and CONV_NUM_INNER=25 inner sweeps are run, tracking
% the surrogate objective G(theta_r,nu) = A - y*B (Eq. 31a) after every
% sweep. This mirrors exactly how the Algorithm 1 convergence figure
% isolated its coordinate-ascent loop (fixed AoD estimate, many sweeps).
%
% WHY NOT THE OUTER (DINKELBACH) LOOP: a diagnostic run tracking y itself
% across outer Dinkelbach iterations found y coming out NEGATIVE and
% monotonically decreasing (converging to a fixed point, but the wrong
% sign/direction for an SINR) -- traced to ABfromHbarK's denominator B
% not being provably non-negative when eta_K (per-AP power) varies across
% APs, in the uploaded coupledCommOpt.m as-is. That is a separate,
% unresolved question about the coupled communication SINR model, out of
% scope for this figure; G(theta_r,nu)=A-y*B for a FIXED y sidesteps it
% entirely and is what Proposition 2 actually proves is monotone.
%
% Method: runPhaseIITrial_convergence.m (an instrumented copy of
% runPhaseIITrial.m -- Fig7_generate.m/Fig. 6's actual driver is
% untouched) calls coupledCommOpt_conv.m (verified numerically identical
% to coupledCommOpt.m to machine precision, just vectorized for speed)
% with num_outer=1, num_inner=25, and returns the per-sweep Ghist trace.
% The UAV location is assumed PERFECTLY known (theta_assumed=theta_true)
% so the plot isolates Algorithm 2's own convergence from Phase-I sensing
% error. Repeated over ntrials random UAV locations per N in {80,140,200}.
% Each trial's trace is normalized by its own final (sweep-25) value.

clear; close all; rng(13);

M=30; K=3; U=1; L=1;
Mmr=40; Mmr1=10; Mmr2=4;
f_c=1.9; squareLength=320;
B=20e6; noiseFigure=9;
noiseVariancedBm=-1*(-174+10*log10(B)+noiseFigure);
noise_DL=10^(-noiseVariancedBm/10);
P_Tm=200; P_T=10*log10(P_Tm);
pd = 1000;              % mW per AP -- reliable-detection operating point (see Fig3/4)
ntrials = 100;          % random UAV locations averaged per N
Sth = 0.1; lambda0 = 1; Tm = 6;   % unused by the 'coupled' branch, kept for the call signature

AP_x_positions=load('AP_x_positions.mat').AP_x_positions;
AP_y_positions=load('AP_y_positions.mat').AP_y_positions;
AP_z_position=ones(M,1).*15;
RIS_x_positions=0; RIS_y_positions=0; RIS_z_positions=25;
APr_x_position=load('APr_x_position.mat').APr_x_position;
APr_y_position=load('APr_y_position.mat').APr_y_position;
APr_z_position=22;

N_vec = [80,140,200];
CONV_NUM_INNER = 25;

Gnorm_all = zeros(CONV_NUM_INNER, ntrials, numel(N_vec));

for ni=1:numel(N_vec)
    N=N_vec(ni); N1=min(10,N); N2=max(1,round(N/N1));
    for t=1:ntrials
        theta_al = 13+7*rand();
        theta_az = 8+7*rand();
        [~,~,~,~,Ghist] = runPhaseIITrial_convergence('coupled', theta_al,theta_az, theta_al,theta_az, ...
            N,N1,N2, Mmr,Mmr1,Mmr2, pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, APr_x_position,APr_y_position,APr_z_position, ...
            K,U,L, f_c,P_Tm,P_T,squareLength, Sth, lambda0, Tm);
        assert(all(diff(Ghist) >= -1e-6*max(abs(Ghist))), 'Ghist not monotone -- Prop. 2 violated, investigate');
        Gnorm_all(:,t,ni) = Ghist ./ Ghist(end);
    end
    m = mean(Gnorm_all(:,:,ni),2);
    printf('N=%d: mean optimality gap (1-Gnorm) per sweep:\n', N);
    printf('  %.3e\n', 1-m);

    floor_sweep = zeros(ntrials,1);
    for t=1:ntrials
        idx = find(Gnorm_all(:,t,ni)==1, 1, 'first');
        if isempty(idx), idx = CONV_NUM_INNER; end
        floor_sweep(t) = idx;
    end
    printf('N=%d: per-trial sweeps-to-floor -- min=%d, median=%.1f, mean=%.2f, max=%d\n', ...
        N, min(floor_sweep), median(floor_sweep), mean(floor_sweep), max(floor_sweep));
    floor_sweep_all{ni} = floor_sweep; %#ok<AGROW>
end

Gmean = squeeze(mean(Gnorm_all,2));   % CONV_NUM_INNER x numel(N_vec)

FLOOR_EPS = 1e-9;
Gap = max(1 - Gmean, FLOOR_EPS);

save('Fig_convergence_alg2_data.mat','N_vec','Gnorm_all','Gmean','Gap','floor_sweep_all');

% Okabe-Ito colorblind-safe categorical triplet, fixed order by N (same
% style as the Algorithm 1 convergence figure)
colors = [0.000 0.447 0.698;   % blue,   N=80
          0.902 0.624 0.000;   % orange, N=140
          0.000 0.620 0.451]; % green,  N=200
mk = {'-s','-d','-o'};

PLOT_SWEEPS = CONV_NUM_INNER;
sweeps = 1:PLOT_SWEEPS;

figure('visible','off'); hold on; grid on;
for ni=1:numel(N_vec)
    semilogy(sweeps, Gap(1:PLOT_SWEEPS,ni), mk{ni}, 'LineWidth',1.6,'MarkerSize',6, ...
        'Color',colors(ni,:), 'MarkerFaceColor',colors(ni,:), ...
        'DisplayName',sprintf('N = %d',N_vec(ni)));
end

xlabel('Sweep index (Algorithm 2 inner coordinate-ascent step)');
ylabel('Optimality gap  1 - G(\theta_r,\nu) / G_{final}');
title('Convergence of Algorithm 2 (Coupled STAR-RIS Communication)');
legend('Location','northeast'); xlim([1 PLOT_SWEEPS]); ylim([FLOOR_EPS 1e-1]);
set(gca,'YScale','log');

print('Fig_convergence_alg2.png','-dpng','-r150');
disp('Saved Fig_convergence_alg2.png and Fig_convergence_alg2_data.mat');
