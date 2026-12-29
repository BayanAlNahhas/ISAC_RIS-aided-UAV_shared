% I will use this function to generate the channels.
% The reason I need this function is because I need to regenerate the
% channels after maximizing the sensing SNR by optimizing the theta trasmit
% beamforming.

function[h_AP_UAV,h_APr_UAV,h_AP_RIS,h_RIS_UAV,h_AP_GUE,h_RIS_GUE,h_AP_RIS_UAV,h_AP_RIS_GUE,K_fact_d_AP_GUE,K_fact_d,h_bar_AP_GUE,h_bar_RIS_GUE,h_APr_RIS_UAV,H_APr_RIS]=channelGeneration(UAV_z_position,dist_AP_UAV,lambda,P_L_AP_UAV,dist_APr_UAV,P_L_APr_UAV,theta_AP_RIS_al,theta_AP_RIS_az,theta_RIS_UAV_al,theta_RIS_UAV_az,dist_UAV_RIS,dist_AP_GUE,P_L_AP_GUE,dist_GUE_RIS,theta_GUE_RIS_al,theta_GUE_RIS_az,P_L_AP_RIS_UAV,theta_APr_UAV_az,theta_APr_UAV_al,Mmr,Mmr1,Mmr2,M,N,N1,N2,U,L,K,P_L_AP_RIS_GUE, Theta1,theta_AP_GUE,theta_AP_UAV,dist_RIS_APr_horz,P_L_APr_RIS_UAV)

%% AP to UAV (LoS) channel
dIRS1=1;dIRS2=1;
% The probability of Los
d1=max((294.05*log(UAV_z_position(1))-432.94),18);
p1=233.98*log(UAV_z_position(1))-0.95;

for m=1:M
    for u=1:U
h_00(m,u)=exp((-1i*2*pi*dist_AP_UAV(m,u))/lambda);%exp(-1i*theta_AP_UAV(m));% for the precoder
h_0(m,u)= sqrt(P_L_AP_UAV(m,u))*h_00(m,u);
    end
end

for m=1:M
    for u=1:U
        if dist_AP_UAV(m,u)>d1
   PLoS_UAV(m,u)=d1/dist_AP_UAV(m,u)+exp(-dist_AP_UAV(m,u)/p1)*(1-d1/dist_AP_UAV(m,u));
   K_fact_AP_UAV(m,u)=PLoS_UAV(m,u)/(PLoS_UAV(m,u)+1);
   h_AP_UAV(m,u)=(sqrt(P_L_AP_UAV(m,u)/(K_fact_AP_UAV(m,u)+1))*(randn(1,1)+1i*randn(1,1))./sqrt(2))+(sqrt((P_L_AP_UAV(m,u)*K_fact_AP_UAV(m,u))/(K_fact_AP_UAV(m,u)+1))*(exp((-1i*2*pi*dist_AP_UAV(m,u))/lambda)));
        else
   PLoS_UAV(m,u)=1;
   h_AP_UAV(m,u)=sqrt(P_L_AP_UAV(m,u))*exp((-1i*2*pi*theta_AP_UAV(m,u))/lambda);%exp((-1i*2*pi*dist_AP_UAV(m,u))/lambda);
    end
    end
end

%% UAV to AP r (LoS) channel
% The probability of Los


for u=1:U
%h_UAV_APr=[];
h_APr_UAV=sqrt(P_L_APr_UAV).*kron([exp(1i*([1:Mmr1]-1)*2*pi*dIRS1*cosd(theta_APr_UAV_al)*sind(theta_APr_UAV_az))].',[exp(1i*([1:Mmr2]-1)*2*pi*dIRS2*sind(theta_APr_UAV_al)*sind(theta_APr_UAV_az))].').';
end

% Single Antenna AP receiever.
% %     for u=1:U
% %         if dist_APr_UAV>d1
% %    PLoS_UAVr=d1/dist_APr_UAV+exp(-dist_APr_UAV/p1)*(1-d1/dist_APr_UAV);
% %    K_fact_APr_UAV=PLoS_UAVr/(PLoS_UAVr+1);
% %    h_APr_UAV=(sqrt(P_L_APr_UAV/(K_fact_APr_UAV+1))*(randn(1,1)+1i*randn(1,1))./sqrt(2))+(sqrt((P_L_APr_UAV*K_fact_APr_UAV)/(K_fact_APr_UAV+1))*(exp((-1i*2*pi*dist_APr_UAV)/lambda)));
% %         else
% %    PLoS_UAVr=1;
% %    h_APr_UAV=sqrt(P_L_APr_UAV)*exp((-1i*2*pi*dist_APr_UAV)/lambda);
% %     end
% %     end


    
%% AP-RIS channel

% The second attempt at defining the LoS channel between 
dIRS1=1;dIRS2=1;dBS=1;
for l=1:L
    clear h_AP_RIS1
for m=1:M
    h_AP_RISs=[];
    h_AP_RISs=kron([exp(1i*([1:N1]-1)*2*pi*dIRS1*cosd(theta_AP_RIS_al(m,l))*sind(theta_AP_RIS_az(m,l)))].',[exp(1i*([1:N2]-1)*2*pi*dIRS2*sind(theta_AP_RIS_al(m,l))*sind(theta_AP_RIS_az(m,l)))].');
    h_AP_RIS1(m,:)=h_AP_RISs.';
end
h_AP_RIS{l}=h_AP_RIS1;
end
%% RIS-UAV channel
% Next we define the channel between RIS1 and UAV (LoS)

for u=1:U
   for l=1:L
h_RIS1_UAV=[];
h_RIS1_UAV= kron([exp(1i*([1:N1]-1)*2*pi*dIRS1*cosd(theta_RIS_UAV_al(u,l))*sind(theta_RIS_UAV_az(u,l)))].',[exp(1i*([1:N2]-1)*2*pi*dIRS2*sind(theta_RIS_UAV_al(u,l))*sind(theta_RIS_UAV_az(u,l)))].');
h_RIS11_UAV(l,:)=h_RIS1_UAV.';
    end
  h_RIS_UAV1{u}=h_RIS11_UAV;     
end

for l=1:L
    for u=1:U
        if dist_UAV_RIS(u,l)>d1
   PLoS_RUAV(u,l)=d1/dist_UAV_RIS(u,l)+exp(-dist_UAV_RIS(u,l)/p1)*(1-d1/dist_UAV_RIS(u,l));
   K_fact_RIS_UAV(u,l)=PLoS_RUAV(u,l)/(PLoS_RUAV(u,l)+1);
   h_RIS_UAV{u}(l,:)=(sqrt(1/(K_fact_RIS_UAV(u,l)+1)).*(randn(N,1)+1i*randn(N,1))./sqrt(2))+(sqrt((K_fact_RIS_UAV(u,l))/(K_fact_RIS_UAV(u,l)+1)).*h_RIS_UAV1{u}(l,:)).';
        else
   PLoS_RUAV(u,l)=1;
   h_RIS_UAV{u}=h_RIS_UAV1{u};
    end
    end
end
    


%% RIS- AP r channel
H_APr_RIS=zeros(Mmr,N);
for mm=1:Mmr
for n1=1:N1
    for n2=1:N2
        nn=(n1-1)*N2+n2-1+1;
    x(n1,n2)=sqrt(dist_RIS_APr_horz^2+((n2-1)*dIRS2)^2+((n1-1)*dIRS1-(mm-1)*dBS)^2);
H_APr_RIS(mm,nn)=exp(1i*2*pi.*x(n1,n2));
    end
end
end


    %% UAV-RIS-APr channel
% here we build the sum term for the UAV user 

h_APr_RIS_UAV=sqrt(P_L_APr_RIS_UAV).*H_APr_RIS* Theta1{1,1}* h_RIS_UAV{1,1}(1,:).';   



%% AP-GUE channel

for m=1:M
    for k=1:K
    if  dist_AP_GUE(m,k)<300   
% Rician channel K Factor 
K_fact_d_AP_GUE(m,k)=10^((13-0.03*dist_AP_GUE(m,k))/10);%Plos/(1-Plos);%
    else
  K_fact_d_AP_GUE(m,k)=0;      
    end
    end
end

for m=1:M
    for k=1:K
h_bar_AP_GUE(m,k)= exp((-1i*2*pi*theta_AP_GUE(m,k))/lambda);  %  exp((-1i*2*pi*dist_AP_GUE(m,k))/lambda);%sin(theta_k))];%%
    end
end

for m=1:M
    for k=1:K
    h_AP_GUE11(m,k)=(sqrt(1/(K_fact_d_AP_GUE(m,k)+1))*(randn(1,1)+1i*randn(1,1))./sqrt(2))+((sqrt(K_fact_d_AP_GUE(m,k)/(K_fact_d_AP_GUE(m,k)+1))*h_bar_AP_GUE(m,k)));
    h_AP_GUE(m,k)=sqrt(P_L_AP_GUE(m,k))*h_AP_GUE11(m,k);
    end
end

%% RIS-GUE link

for k=1:K
    for l=1:L
    if  dist_GUE_RIS(l,k)<300   
% Rician channel K Factor 
K_fact_d(l,k)=10^((13-0.03*dist_GUE_RIS(l,k))/10);%Plos/(1-Plos);%
    else
  K_fact_d(l,k)=0;   
    end
end
end

for k=1:K   
    for l=1:L
         h_bar_RIS1_GUE11=[];
         h_bar_RIS1_GUE11=kron([exp(1i*([1:N1]-1)*2*pi*dIRS1*cos(theta_GUE_RIS_al(l,k))*sin(theta_GUE_RIS_az(l,k)))].',[exp(1i*([1:N2]-1)*2*pi*dIRS2*sin(theta_GUE_RIS_al(l,k))*sin(theta_GUE_RIS_az(l,k)))].');
         h_bar_RIS1_GUE1(l,:)=h_bar_RIS1_GUE11;
    end
h_bar_RIS_GUE{k}=h_bar_RIS1_GUE1;
end

for l=1:L
    for k=1:K
h_RIS_GUE{k}(l,:)=(sqrt(1/(K_fact_d(l,k)+1)).*((randn(N,1)+1i*randn(N,1))./sqrt(2)))+(sqrt(K_fact_d(l,k)/(K_fact_d(l,k)+1)).*h_bar_RIS_GUE{k}(l,:)).';
    end
end



%% AP-RIS-UAV channel

% here we build the sum term for the UAV user 
for m=1:M
for u=1:U
        h_AP_RIS_UAVsumm=0;
for l=1:L
   h_AP_RIS_UAVsumm=h_AP_RIS_UAVsumm+sqrt(P_L_AP_RIS_UAV{u}(m,l)).* h_RIS_UAV{u}(l,:)* Theta1{1,1}*h_AP_RIS{l}(m,:).';   
end
h_AP_RIS_UAV(m,u)=h_AP_RIS_UAVsumm;
end
end

% % for m=1:M
% %     for u=1:U
% %     h_AP_RIS_UAV(m,u)=h_AP_UAV(m,u)+h_AP_RIS_UAVsum(m,u);
% %     end
% % end

%% AP-RIS-GUE
% In this section, we will define the channel AP-RIS1-GUE1. Similar to
% AP-RIS1-UAV, this requires defining AP-RIS1 (which we already have), and
% then the RIS1-GUE1 channel which is a non-LoS rayleigh fading channel.

% AP-RIS1-GUE1
for m=1:M
    for k=1:K    
        h_AP_RIS_GUEsumm=0;
        %h_AP_RIS_GUEcovsum=0;
for l=1:L
   h_AP_RIS_GUEsumm=h_AP_RIS_GUEsumm+ sqrt(P_L_AP_RIS_GUE{k}(m,l)).*h_RIS_GUE{k}(l,:)* Theta1{1,1}*h_AP_RIS{l}(m,:).'; 
   %h_AP_RIS_GUEcovsum=h_AP_RIS_GUEcovsum+ (sqrt(P_L_AP_RIS_GUE{k}(m,l)/(K_fact_d(l,k)+1))*sqrt(P_L_AP_RIS_GUE{k}(m,ll)/(K_fact_d(ll,k)+1))).*h_AP_RIS{l}(m,:)* Theta1*Theta1'*(h_AP_RIS{l}(m,:))'+(P_L_AP_RIS_GUE{k}(m,l)*K_fact_d(l,k)/(K_fact_d(l,k)+1)).*((h_bar_RIS_GUE{k}(l,:)))*((h_bar_RIS_GUE{k}(l,:)))';
end
    h_AP_RIS_GUE(m,k)=h_AP_RIS_GUEsumm;
    %h_AP_RIS_GUEcov(m,k)=h_AP_RIS_GUEcovsum;
    end
end

end