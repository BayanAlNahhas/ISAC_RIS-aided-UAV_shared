% In this fnction, we will optimize the RIS phase-shifts all RISs
function[v_opt_n]=RIS_opt(Theta_n,h_AP_UAV,h_AP_RIS,h_RIS_UAV,v_opt_nn,v_opt_oo,L,M,K,w,h_APr_UAV,h_AP_RIS_GUE,h_AP_GUE,P_L_APr_RIS_UAV,H_APr_RIS,h_APr_RIS_UAV) %tau_t,P_u,P_L_AP_GUE,K_fact_d_AP_GUE,P_AP_user,h_bar_AP_GUE,P_L_AP_RIS_GUE,K_fact_d,h_bar_RIS_GUE,h_RIS_GUE,noise_DL,CH,K_tot,h_AP_user,h_AP_RIS_user)
%SINRth=1;

%SINRg=0;


%% Closed-form solution of (P1'), Eq. (37) in the updated paper (idealized
% independent-phase upper bound, Sec. IV-C.1).
% theta_t,n^opt = 1/sqrt(2) * exp(j*( varrho_o - arg(a_n) )), where
%   varrho_o = arg( w^H * h_AP_UAV )                     (Eq. 21)
%   a        = diag(h_RIS_UAV)^H * h_AP_RIS^H * w         (Eq. 22, per-element)
% w is the (frozen) combined GUE precoding direction sum_i q_i, h_AP_UAV is
% the direct AP->UAV LoS channel h_bar_0,K, h_AP_RIS is H_1^[T] (AP->RIS),
% and h_RIS_UAV is h_bar_2,K (RIS->UAV), all evaluated at the (re-)estimated
% UAV location. This closed form does not depend on the previous Theta_n,
% so it is evaluated directly (single shot) rather than iterated.
if L==1
    h_AP_RIS_UAVsumm=zeros(M,1);
end
phi_o=angle((w)'*((h_AP_UAV)));
a=((diag(h_RIS_UAV{1,1})').'*(h_AP_RIS{1,1})'*((w)').');
phi_opt=phi_o-angle(a);
v_opt_n=(1/sqrt(2)).*exp(1j*phi_opt);

end
