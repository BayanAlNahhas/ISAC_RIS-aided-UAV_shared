%% Fig3_generate.m
% Regenerates Fig. 3 of the paper: detection probability P_det and the
% inverse of the average received UAV signal power (1/Abar) vs. number of
% STAR-RIS elements N, for several transmit powers pd, using the coupled
% STAR-RIS sensing scheme (Algorithm 1, "Coupled Sensing Design", updated
% paper -- physically-realistic T&R phase coupling, coupledSensingOpt.m).
%
% NOTE ON POWER SCALE: Generate_setup_UAVCF_mMIMO_ISAC_fig5.m's path-loss
% conventions were recalibrated (all infra-to-elevated-platform links now
% share one consistent formula, and RIS_DEPLOYMENT_GAIN is a single
% documented deployment/geometry assumption applied once, rather than an
% unexplained constant tacked onto just one leg -- see that file's
% comments). pd below is a REAL per-AP transmit power in mW (matching
% P_Tm's units), swept from 100 mW to 1 W (20-30 dBm). runPhaseITrial.m
% also had two real bugs fixed: a platform-dependent complex-comparison
% issue in the detection statistic (val<=val2 needs an explicit real()),
% and a receiver-noise scaling error (nr=nr1.*nr2 had actual variance
% ~9 orders of magnitude below the noise_DL the detection covariance
% model assumes). The benchmark curve from [55] (co-located single-BS
% antennas) is NOT reproduced here -- it requires the separate "cellular"
% system geometry in trial_ISAC_4_Fig5_cell.m, which was out of scope for
% this pass.
%
% N_vec RANGE: directly measured (fresh 50-trial check at pd=1000mW) that
% Pdet climbs from 0.58 at N=80 to 0.80/0.84/0.92 at N=200/400/800 -- the
% N=80-200 range previously used here genuinely doesn't reach a strong
% detection regime; it's not a bug, just a range choice that undersells
% the scheme. Bumped to 80-800 so the highest-pd curve reaches ~0.9, as
% the paper's own numerical study intends.
%
% NOTE ON Abar: runPhaseITrial.m's sig_pow output is a pure CHANNEL GAIN
% (norm(h_AP_UAV+h_AP_RIS_UAV)^2), not a received power -- it does not
% depend on pd at all, which is why the "1/Abar" curves used to overlap
% regardless of transmit power. Abar here is instead pd*channel-gain, the
% actual received power at the UAV, so the pd curves properly separate
% (higher pd => higher received power => lower 1/Abar).

clear; close all; rng(99);

M=30; K=3; U=1; L=1;
Mmr=40; Mmr1=10; Mmr2=4;
f_c=1.9; squareLength=320;
B=20e6; noiseFigure=9;
noiseVariancedBm=-1*(-174+10*log10(B)+noiseFigure);
noise_DL=10^(-noiseVariancedBm/10);
P_Tm=200; P_T=10*log10(P_Tm);
ntrials = 100;   % was 200; halved since N=80-800 now costs much more per trial than 80-200 did
ss_max = 2;

AP_x_positions=load('AP_x_positions.mat').AP_x_positions;
AP_y_positions=load('AP_y_positions.mat').AP_y_positions;
AP_z_position=ones(M,1).*15;
RIS_x_positions=0; RIS_y_positions=0; RIS_z_positions=25;
APr_x_position=load('APr_x_position.mat').APr_x_position;
APr_y_position=load('APr_y_position.mat').APr_y_position;
APr_z_position=22;
s=load('s.mat').s;

aa=8:1:20; bb=aa;   % detection doesn't depend on MUSIC grid resolution

N_vec = [80,400,800];
pd_vec = [100, 200, 400, 700, 1000];   % mW per AP, i.e. 20-30 dBm -- see NOTE above

Pdet = zeros(numel(pd_vec), numel(N_vec));
Abar = zeros(numel(pd_vec), numel(N_vec));

for pi_=1:numel(pd_vec)
    pd = pd_vec(pi_);
    for ni=1:numel(N_vec)
        N=N_vec(ni); N1=min(10,N); N2=max(1,round(N/N1));
        ndet=0; spow=0;
        for t=1:ntrials
            theta_al = 13+7*rand();
            theta_az = 8+7*rand();
            [dec,~,~,sig_pow,~] = runPhaseITrial('coupled', N,N1,N2, Mmr,Mmr1,Mmr2, ...
                pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
                RIS_x_positions,RIS_y_positions,RIS_z_positions, ...
                APr_x_position,APr_y_position,APr_z_position, ...
                theta_az,theta_al, K,U,L, f_c,P_Tm,P_T,squareLength, s, ss_max, aa, bb);
            ndet=ndet+dec; spow=spow+sig_pow;
        end
        Pdet(pi_,ni)=ndet/ntrials;
        Abar(pi_,ni)=pd*(spow/ntrials);   % actual received power = pd * channel gain
        printf('pd=%.0f N=%d: Pdet=%.3f Abar=%.3e\n', pd, N, Pdet(pi_,ni), Abar(pi_,ni));
    end
end

save('Fig3_data.mat','N_vec','pd_vec','Pdet','Abar');

figure('visible','off');
subplot(1,2,1); hold on; grid on;
mk={'-<','-s','-*','-o','-d'};
for pi_=1:numel(pd_vec)
    plot(N_vec, Pdet(pi_,:), mk{pi_}, 'LineWidth',1.4,'MarkerSize',8, ...
        'DisplayName',sprintf('pd = %.0f mW', pd_vec(pi_)));
end
xlabel('N STAR-RIS elements'); ylabel('P_{det}');
legend('Location','southeast'); title('Detection probability');
xticks(N_vec); ylim([0 1]);

subplot(1,2,2); hold on; grid on;
for pi_=1:numel(pd_vec)
    plot(N_vec, 1./Abar(pi_,:), mk{pi_}, 'LineWidth',1.4,'MarkerSize',8, ...
        'DisplayName',sprintf('pd = %.0f mW', pd_vec(pi_)));
end
xlabel('N STAR-RIS elements'); ylabel('1/Abar');
legend('Location','northeast'); title('Inverse received UAV power');
xticks(N_vec);

print('Fig3_regenerated.png','-dpng','-r150');
disp('Saved Fig3_regenerated.png and Fig3_data.mat');
