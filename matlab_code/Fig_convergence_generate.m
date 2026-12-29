%% Fig_convergence_generate.m
% Convergence plot for Algorithm 1 (Coupled STAR-RIS Sensing Algorithm,
% paper p.8): the block-coordinate-ascent sweep over the RIS reflection
% phases {theta_r,n} and signs {nu_n} (Eq. 25/28), which Proposition 1
% proves is monotone in the sensing objective F(theta_r,nu) (Eq. 24) and
% converges to a stationary point.
%
% Method: for a fixed channel realization/AoD estimate (one outer
% Algorithm-1 iteration, ss_max=1), coupledSensingOpt.m is run for
% CONV_NUM_SWEEPS=25 sweeps instead of the production value of 3, logging
% F after every sweep (runPhaseITrial_convergence.m, an instrumented copy
% of runPhaseITrial.m -- Fig3/4/5's actual driver is untouched). This is
% repeated over ntrials random UAV locations per N so the plotted curve is
% not a single noisy realization. Each trial's trace is normalized by its
% own final (sweep-25) value, since raw F scales with N and channel
% realization and only the *shape* of convergence is of interest here.

clear; close all; rng(7);

M=30; K=3; U=1; L=1;
Mmr=40; Mmr1=10; Mmr2=4;
f_c=1.9; squareLength=320;
B=20e6; noiseFigure=9;
noiseVariancedBm=-1*(-174+10*log10(B)+noiseFigure);
noise_DL=10^(-noiseVariancedBm/10);
P_Tm=200; P_T=10*log10(P_Tm);
pd = 1000;              % mW per AP -- reliable-detection operating point (see Fig3/4)
ntrials = 100;          % random UAV locations averaged per N
ss_max = 1;             % single outer Algorithm-1 iteration: isolates the
                         % coordinate-ascent sweep loop for the convergence trace

AP_x_positions=load('AP_x_positions.mat').AP_x_positions;
AP_y_positions=load('AP_y_positions.mat').AP_y_positions;
AP_z_position=ones(M,1).*15;
RIS_x_positions=0; RIS_y_positions=0; RIS_z_positions=25;
APr_x_position=load('APr_x_position.mat').APr_x_position;
APr_y_position=load('APr_y_position.mat').APr_y_position;
APr_z_position=22;
s=load('s.mat').s;

aa=8:1:20; bb=aa;

N_vec = [80,140,200];
CONV_NUM_SWEEPS = 25;

Fnorm_all = zeros(CONV_NUM_SWEEPS, ntrials, numel(N_vec));

for ni=1:numel(N_vec)
    N=N_vec(ni); N1=min(10,N); N2=max(1,round(N/N1));
    for t=1:ntrials
        theta_al = 13+7*rand();
        theta_az = 8+7*rand();
        [~,~,~,~,~,Fhist] = runPhaseITrial_convergence('coupled', N,N1,N2, Mmr,Mmr1,Mmr2, ...
            pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
            RIS_x_positions,RIS_y_positions,RIS_z_positions, ...
            APr_x_position,APr_y_position,APr_z_position, ...
            theta_az,theta_al, K,U,L, f_c,P_Tm,P_T,squareLength, s, ss_max, aa, bb);
        Fnorm_all(:,t,ni) = Fhist ./ Fhist(end);
    end
    m = mean(Fnorm_all(:,:,ni),2);
    printf('N=%d: mean optimality gap (1-Fnorm) per sweep:\n', N);
    printf('  %.3e\n', 1-m);

    % Per-trial diagnostic: first sweep at which THIS trial's own trace
    % hits its exact fixed point (Fhist(sweep)==Fhist(end)), to see the
    % distribution across trials rather than just the pooled mean curve.
    floor_sweep = zeros(ntrials,1);
    for t=1:ntrials
        idx = find(Fnorm_all(:,t,ni)==1, 1, 'first');
        floor_sweep(t) = idx;
    end
    printf('N=%d: per-trial sweeps-to-floor -- min=%d, median=%.1f, mean=%.2f, max=%d\n', ...
        N, min(floor_sweep), median(floor_sweep), mean(floor_sweep), max(floor_sweep));
    floor_sweep_all{ni} = floor_sweep; %#ok<AGROW>
end

Fmean = squeeze(mean(Fnorm_all,2));      % CONV_NUM_SWEEPS x numel(N_vec)
Fstd  = squeeze(std(Fnorm_all,0,2));

% Optimality gap = distance of the sweep-by-sweep objective from its own
% sweep-25 (converged) value, floored at FLOOR_EPS purely so exact-zero
% gaps (reached once the coordinate-ascent loop has fully settled) still
% render on the log axis instead of vanishing. Kept well below the
% smallest non-zero gap actually observed (~1e-8) so no curve's tail is
% clipped before it truly bottoms out -- an earlier 1e-6 floor visually
% hid N=200 continuing to improve out to sweep 15.
FLOOR_EPS = 1e-9;
Gap = max(1 - Fmean, FLOOR_EPS);   % CONV_NUM_SWEEPS x numel(N_vec)

save('Fig_convergence_data.mat','N_vec','Fnorm_all','Fmean','Fstd','Gap','floor_sweep_all');

% Okabe-Ito colorblind-safe categorical triplet, fixed order by N
colors = [0.000 0.447 0.698;   % blue,   N=80
          0.902 0.624 0.000;   % orange, N=140
          0.000 0.620 0.451]; % green,  N=200
mk = {'-s','-d','-o'};

PLOT_SWEEPS = 16;   % all three curves have reached the numerical floor by here
sweeps = 1:PLOT_SWEEPS;

figure('visible','off'); hold on; grid on;
for ni=1:numel(N_vec)
    semilogy(sweeps, Gap(1:PLOT_SWEEPS,ni), mk{ni}, 'LineWidth',1.6,'MarkerSize',6, ...
        'Color',colors(ni,:), 'MarkerFaceColor',colors(ni,:), ...
        'DisplayName',sprintf('N = %d',N_vec(ni)));
end

xlabel('Sweep index (Algorithm 1 coordinate-ascent step)');
ylabel('Optimality gap  1 - F(\theta_r,\nu)/F_{final}');
title('Convergence of Algorithm 1 (Coupled STAR-RIS Sensing)');
legend('Location','northeast'); xlim([1 PLOT_SWEEPS]); ylim([FLOOR_EPS 1e-1]);
set(gca,'YScale','log');

print('Fig_convergence.png','-dpng','-r150');
disp('Saved Fig_convergence.png and Fig_convergence_data.mat');
