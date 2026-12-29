function[SINR_GUE_Rs, SINR_UAV_Rs,y_opt]=SINRFunc_ISAC(P_L_AP_GUE,P_L_AP_UAV,K_fact_d_AP_GUE,M,K, L,h_AP_RIS_UAV,P_AP_user,h_AP_UAV,h_bar_AP_GUE,P_L_AP_RIS_GUE,P_L_AP_RIS_UAV,h_AP_RIS,Theta_R, Theta_T,K_fact_d,h_bar_RIS_GUE,h_RIS_GUE,h_RIS_UAV,noise_DL,CH,K_tot,N,U,h_AP_UAV_est,h_RIS_UAV_est)

% You have a K by K power allocation matrix developed for each AP m, such
% that all GUEs that are served by AP m are allocated a porportional
% power based on their channel gain, and all UAVs also.


%% Now I need you to develop an M by M power allocation matrix for each user k, to use it in the SINR expression
for k=1:K_tot
    D_kk=zeros(M,M);
    for m=1:M
    D_kk(m,m)=P_AP_user{m}(k,k);
    end
   D_k{k}=D_kk;
end


%% Define the LoS channels for GUEs
for m=1:M
    for k=1:K
        h_AP_RIS_GUEsumm=0;
        h_bar_APGUE(m,k)=sqrt(P_L_AP_GUE(m,k))*((sqrt(K_fact_d_AP_GUE(m,k)/(K_fact_d_AP_GUE(m,k)+1))*h_bar_AP_GUE(m,k)));
        for l=1:L
         h_AP_RIS_GUEsumm=h_AP_RIS_GUEsumm+ sqrt(P_L_AP_RIS_GUE{k}(m,l)).*h_AP_RIS{l}(m,:)* Theta_R{l}*(sqrt(K_fact_d(l,k)/(K_fact_d(l,k)+1)).*h_bar_RIS_GUE{k}(l,:)).';
        end
        h_bar_GUE(m,k)=h_bar_APGUE(m,k)+h_AP_RIS_GUEsumm;
    end
end

%% Define the LoS channels for UAV
% Define AP-RIS-UAV again with the new Theta_T but with same actual
% channels

for m=1:M
for u=1:U
        h_AP_RIS_UAVsumm=0;
for l=1:L
   h_AP_RIS_UAVsumm=h_AP_RIS_UAVsumm+sqrt(P_L_AP_RIS_UAV{u}(m,l)).*h_AP_RIS{l}(m,:)* Theta_T* h_RIS_UAV{u}(l,:).';
end
% h_AP_RIS_UAV(m,u)=h_AP_RIS_UAVsumm;
end
h_bar_UAV(m,u)=h_AP_UAV(m,u)+h_AP_RIS_UAVsumm;
end


%% Define the h_bar_UAV_est channel (defined under the estimated angles)

for m=1:M
for u=1:U
        h_AP_RIS_UAVsumm_est=0;
for l=1:L
   h_AP_RIS_UAVsumm_est=h_AP_RIS_UAVsumm_est+sqrt(P_L_AP_RIS_UAV{u}(m,l)).*h_AP_RIS{l}(m,:)* Theta_T* h_RIS_UAV_est{u}(l,:).';
end
% h_AP_RIS_UAV(m,u)=h_AP_RIS_UAVsumm;
end
h_bar_UAV_est(m,u)=h_AP_UAV_est(m,u)+h_AP_RIS_UAVsumm_est;
end

%%
% develop some covariance matrices for GUE rayleigh channels

for k=1:K
    MM1=zeros(M,M);
    for l=1:L
        MM1=MM1+repmat((P_L_AP_RIS_GUE{k}(:,l)),[1,N]).*h_AP_RIS{l}* Theta_R{l}*Theta_R{l}'*h_AP_RIS{l}';% h_RIS_GUE{k}(l,:).';
    end
    M1{k}=MM1;
end
for k=1:K
   Rho_k{k}=((P_L_AP_GUE(:,k))./(K_fact_d_AP_GUE(:,k)+1).*eye(M,M))+M1{k};
   %J_k{k}=inv((tau_t*P_u).*Rho_k{k}+(noise_DL.*eye(M,M)));
end

%% SINR of UAV

% FOR UAV:
for u=1:U
 num1_UAV=zeros(M,1);
 denom1_UAV=zeros(M,1);

% Numerator terms
num1_UAV=(h_bar_UAV_est(:,u)'*((sqrt(D_k{K+u}))'*(h_bar_UAV(:,u))));%(h_AP_UAV(:,u)'*((sqrt(D_k{K+u}))'*(h_AP_UAV(:,u))));

% Denominator Terms
denom1_UAV1=0;
    for kk=1:K
denom1_UAV1=denom1_UAV1+(h_bar_UAV(:,u))'*(sqrt(D_k{kk}))'*(Rho_k{kk})*(sqrt(D_k{kk}))*(h_bar_UAV(:,u))+norm((h_bar_UAV(:,u))'*(sqrt(D_k{kk}))'*(h_bar_GUE(:,kk)))^2;
    end
denom1_UAV_term1=denom1_UAV1;

denom1_UAV2=0;
%     for kk=K+1:K_tot
       % if kk~=K+u
denom1_UAV2=denom1_UAV2+norm((h_bar_UAV_est(:,u))'*(sqrt(D_k{K+1}))'*((h_bar_UAV(:,u))))^2;
        %end
%     end
denom1_UAV_term2=denom1_UAV2;

%SINR_UAV
num_UAV(u)=num1_UAV;
denom_UAV(u)=denom1_UAV_term1-norm((h_bar_UAV_est(:,u))'*(sqrt(D_k{K+u}))'*(h_bar_UAV(:,u)))^2+denom1_UAV_term2;

SINR_UAV_Rs(u)=(norm(num_UAV(u))^2/(abs(denom_UAV(u))+noise_DL));
% rate_UAV1_nG1_Rs(iter)=rate_UAV_nG1_Rs;
end
%  min_SINRInd= find(SINR_UAV_Rs==min(SINR_UAV_Rs));
y_opt=norm(num_UAV(1))^2/(abs(denom_UAV(1))+noise_DL);


if CH==1

%% The SINR for GUE

% FOR GUE:
for k=1:K
 num1_GUE=zeros(M,1);
 denom1_GUE=zeros(M,1);

% Numerator terms
num1_GUE=(trace(sqrt(D_k{k})'*Rho_k{k}))+norm(h_bar_GUE(:,k)'*sqrt(D_k{k})'*h_bar_GUE(:,k));

% denominatior term
denom1_GUE1=0;
    for kk=1:K
        %if kk~=k
denom1_GUE1=denom1_GUE1+norm(h_bar_GUE(:,kk)'*sqrt(D_k{kk})'*h_bar_GUE(:,k))^2+h_bar_GUE(:,kk)'*sqrt(D_k{kk})*Rho_k{k}*sqrt(D_k{kk})'*h_bar_GUE(:,kk)+h_bar_GUE(:,k)'*(sqrt(D_k{kk})'*Rho_k{kk}*sqrt(D_k{kk})*h_bar_GUE(:,k))+trace(Rho_k{k}*sqrt(D_k{kk})*(Rho_k{kk})*sqrt(D_k{kk})');%(h_AP_user(m,k)+h_AP_RIS_user(m,k))*(sqrt(P_AP_user{m}(kk,kk)))*(h_AP_user(m,kk)+h_AP_RIS_user(m,kk))';
        %end
    end
denom1_GUE_term1=denom1_GUE1;

% denominatior term
denom1_GUE2=0;
    for u=1:U
%denom1_GUE2=denom1_GUE2+(h_AP_UAV(:,u)+h_AP_RIS_UAV(:,u))'*sqrt(D_k{K+u})'*Rho_k{k}*sqrt(D_k{K+u})*(h_AP_UAV(:,u)+h_AP_RIS_UAV(:,u))+norm((h_AP_UAV(:,u)+h_AP_RIS_UAV(:,u))'*sqrt(D_k{K+u})'*h_bar_GUE(:,k))^2;
 denom1_GUE2=denom1_GUE2+(h_bar_UAV_est(:,u))'*sqrt(D_k{K+u})'*Rho_k{k}*sqrt(D_k{K+u})*(h_bar_UAV_est(:,u))+norm((h_bar_UAV_est(:,u))'*sqrt(D_k{K+u})'*h_bar_GUE(:,k))^2;

    end
denom1_GUE_term2=denom1_GUE2;

%SINR_UAV
num_UAV_nfG1_Rs=abs(num1_GUE)^2;%abs(num_UAV_nfG1_Rs)^2;%num1_GUE;
denom_UAV_nfG1_Rs=denom1_GUE_term1-norm(h_bar_GUE(:,k)'*sqrt(D_k{k})*h_bar_GUE(:,k))^2+denom1_GUE_term2;

SINR_GUE_Rs(k)=(num_UAV_nfG1_Rs/(abs(denom_UAV_nfG1_Rs)+noise_DL));
% rate_UAV1_nG1_Rs(iter)=rate_UAV_nG1_Rs;

end
else
    SINR_GUE_Rs=0;
end


% % % if CH==1
% % % SINR_UAV_Rs=zeros(U,1);
% % % min_SINRInd=0;
% % % yi_opt=0;
% % % else
% % %

end

