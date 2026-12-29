%% Fig4_generate.m
% Regenerates Fig. 4 of the paper: sum RMSE (Eq. 37) of the UAV's estimated
% elevation/azimuth AoD vs. number of STAR-RIS elements N, for three
% receive-array sizes S = Mmr in {40,50,60}, using the coupled STAR-RIS
% sensing scheme (Algorithm 1, "Coupled Sensing Design", updated paper --
% physically-realistic T&R phase coupling, via runPhaseITrial.m +
% coupledSensingOpt.m). N_vec matches Fig3's 80-200 element range for
% consistency across the paper's figures.
%
% NOTE ON POWER SCALE: Generate_setup_UAVCF_mMIMO_ISAC_fig5.m's path-loss
% conventions were recalibrated (see that file's comments), so pd below is
% a REAL per-AP transmit power in mW (matching P_Tm's units). pd = 1000 mW
% (30 dBm, the top of this study's 100 mW-1 W / 20-30 dBm operating range)
% is used as the "reliable detection" operating point, matching the
% paper's own approach of evaluating RMSE "assuming reliable detection has
% been achieved" (footnote 15). The qualitative trend (RMSE decreasing
% with N and with S) is what this figure demonstrates.

clear; close all; rng(42);

M=30; K=3; U=1; L=1;
Mmr1=10;
f_c=1.9; squareLength=320;
B=20e6; noiseFigure=9;
noiseVariancedBm=-1*(-174+10*log10(B)+noiseFigure);
noise_DL=10^(-noiseVariancedBm/10);
P_Tm=200; P_T=10*log10(P_Tm);
pd = 1000;                 % mW per AP (30 dBm) -- see NOTE above
ntrials = 500;             % Monte-Carlo trials per (N,S) point
ss_max = 4;                % RIS-optimization refinement iterations per trial

AP_x_positions=load('AP_x_positions.mat').AP_x_positions;
AP_y_positions=load('AP_y_positions.mat').AP_y_positions;
AP_z_position=ones(M,1).*15;
RIS_x_positions=0; RIS_y_positions=0; RIS_z_positions=25;
APr_x_position=load('APr_x_position.mat').APr_x_position;
APr_y_position=load('APr_y_position.mat').APr_y_position;
APr_z_position=22;
s=load('s.mat').s;

aa=8:0.2:20; bb=aa;   % MUSIC search grid

N_vec = [80,140,200];   % same STAR-RIS element range as Fig3, for consistency
S_vec = [40,50,60];

sumRMSE = zeros(numel(N_vec), numel(S_vec));

for si = 1:numel(S_vec)
    Mmr = S_vec(si); Mmr2 = Mmr/Mmr1;
    for ni = 1:numel(N_vec)
        N = N_vec(ni); N1 = 10; N2 = N/N1;
        err_al = zeros(ntrials,1);
        err_az = zeros(ntrials,1);
        for t=1:ntrials
            theta_al = 13+7*rand();
            theta_az = 8+7*rand();
            [~,pos_est,pos_true,~,~] = runPhaseITrial('coupled', N,N1,N2, Mmr,Mmr1,Mmr2, ...
                pd, noise_DL, AP_x_positions,AP_y_positions,AP_z_position, ...
                RIS_x_positions,RIS_y_positions,RIS_z_positions, ...
                APr_x_position,APr_y_position,APr_z_position, ...
                theta_az,theta_al, K,U,L, f_c,P_Tm,P_T,squareLength, s, ss_max, aa, bb);
            err_al(t) = pos_est(1)-pos_true(1);
            err_az(t) = pos_est(2)-pos_true(2);
        end
        % Eq. (37): sum RMSE = RMSE_theta + RMSE_phi
        RMSE_al = sqrt(mean(err_al.^2));
        RMSE_az = sqrt(mean(err_az.^2));
        sumRMSE(ni,si) = RMSE_al + RMSE_az;
        printf('S=%d N=%d: sumRMSE=%.4f\n', Mmr, N, sumRMSE(ni,si));
    end
end

save('Fig4_data.mat','N_vec','S_vec','sumRMSE');

figure('visible','off');
hold on; grid on;
mk={'-s','-d','-o'};
for si=1:numel(S_vec)
    plot(N_vec, sumRMSE(:,si), mk{si}, 'LineWidth',1.5,'MarkerSize',8, ...
        'DisplayName',sprintf('S = %d',S_vec(si)));
end
xlabel('N STAR-RIS elements'); ylabel('sum RMSE (\theta)');
legend('Location','best'); title('Fig. 4: sum RMSE vs N (coupled-phase STAR-RIS)');
xticks(N_vec);
print('Fig4_regenerated.png','-dpng','-r150');
disp('Saved Fig4_regenerated.png and Fig4_data.mat');
