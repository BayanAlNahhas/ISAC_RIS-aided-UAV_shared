function[Rmu,Rmk,Rmk_N]=CovarianceFnc(P_L_AP_RIS_GUE,K_fact_d,h_AP_RIS,h_bar_RIS_GUE,Theta1,h_AP_UAV,h_AP_RIS_UAV,P_L_AP_GUE,K_fact_d_AP_GUE,h_bar_AP_GUE,M,K,L,U)
%% Sub-covariance matrix for AP-RIS-GUE channel (the above is not correct)

for m=1:M
    for k=1:K
        h_AP_RIS_GUEcovLOSsumm=0;
        h_AP_RIS_GUEcovNoNLOSsumm=0;
        % LoS channel
        for ll=1:L
            for l=1:L
            h_AP_RIS_GUEcovLOSsumm=h_AP_RIS_GUEcovLOSsumm+(sqrt(P_L_AP_RIS_GUE{k}(m,l)*K_fact_d(l,k)/(K_fact_d(l,k)+1))*sqrt(P_L_AP_RIS_GUE{k}(m,ll)*K_fact_d(ll,k)/(K_fact_d(l,k)+1))).*h_AP_RIS{l}(m,:)*Theta1{l}*(((h_bar_RIS_GUE{k}(l,:))).'*(((h_bar_RIS_GUE{k}(ll,:)))').')*Theta1{l}'*(h_AP_RIS{ll}(m,:))';
            end       
        end 
        % NonLoS channel
        for l=1:L
            h_AP_RIS_GUEcovNoNLOSsumm=h_AP_RIS_GUEcovNoNLOSsumm+(sqrt(P_L_AP_RIS_GUE{k}(m,l)/(K_fact_d(l,k)+1))*sqrt(P_L_AP_RIS_GUE{k}(m,l)/(K_fact_d(l,k)+1))).*h_AP_RIS{l}(m,:)* Theta1{l}*Theta1{l}'*(h_AP_RIS{l}(m,:))';
        end
        h_AP_RIS_GUEcovLOSsum(m,k)=h_AP_RIS_GUEcovLOSsumm; 
        h_AP_RIS_GUEcovNoNLOSsum(m,k)=h_AP_RIS_GUEcovNoNLOSsumm;
        h_AP_RIS_GUEcovsum(m,k)=h_AP_RIS_GUEcovLOSsum(m,k)+h_AP_RIS_GUEcovNoNLOSsum(m,k);
    end
end


%% Correlation matrices

% For the AP-UAV aggregated channel.

for m=1:M  
    for u=1:U
       Rmu(m,u)=h_AP_UAV(m,u)*h_AP_UAV(m,u)'+h_AP_RIS_UAV(m,u)*h_AP_RIS_UAV(m,u)';
    end   
end

% For the AP-GUE aggregated channel.

for m=1:M  
    for k=1:K
       Rmk(m,k)=(P_L_AP_GUE(m,k)/(K_fact_d_AP_GUE(m,k)+1))+((P_L_AP_GUE(m,k)*K_fact_d_AP_GUE(m,k))/(K_fact_d_AP_GUE(m,k)+1))*(h_bar_AP_GUE(m,k).* conj(h_bar_AP_GUE(m,k)))+ h_AP_RIS_GUEcovsum(m,k);%h_AP_UAV(m,u)*h_AP_UAV(m,u)+h_AP_RIS_UAV(m,u)*h_AP_RIS_UAV(m,u);
    end   
end

% Here code the gamma_mi which is the correlation of the nonLoS channel
% only which you will need for the optimal RIS phase configuration.
for m=1:M  
    for k=1:K
       Rmk_N(m,k)=(P_L_AP_GUE(m,k)/(K_fact_d_AP_GUE(m,k)+1))+h_AP_RIS_GUEcovNoNLOSsum(m,k);
    end   
end
end