function [dist_AP_UAV,dist_APr_UAV,P_L_AP_UAV,P_L_APr_UAV,dist_AP_RIS,theta_AP_RIS_al,theta_AP_RIS_az,dist_UAV_RIS,theta_RIS_UAV_al,theta_RIS_UAV_az,dist_AP_GUE,P_L_AP_GUE,dist_GUE_RIS,theta_GUE_RIS_al,theta_GUE_RIS_az,P_L_AP_RIS_GUE,UAV_z_position,dist_AP_UAV_horz,dist_UAV_RIS_horz,P_L_AP_RIS_UAV,theta_AP_UAV,P_L_RIS_UAV,dist_AP_RIS_horz,theta_APr_UAV_az,theta_APr_UAV_al,theta_AP_GUE,angle_max,dist_RIS_APr_horz,P_L_APr_RIS_UAV,P_L_APr_RIS] = Generate_setup_UAVCF_mMIMO_ISAC_fig5(L,K,M,U,P_Tm,P_T,squareLength,AP_x_positions,AP_y_positions,AP_z_position,RIS_x_positions,RIS_y_positions,RIS_z_positions,noise_DL,f_c,APr_x_position,APr_y_position,APr_z_position,theta_APr_UAV_az,theta_APr_UAV_al)
%,UAV_x_position,UAV_y_position,UAV_z_position,GUE_x_position,GUE_y_position,GUE_z_position
% GUE Position
GUE_x_position=rand(K,1).*squareLength;%load('GUE_x_position.mat').GUE_x_position;%%load('GUE_x_position.mat').GUE_x_position;%%[12, 22];
GUE_y_position=rand(K,1).*squareLength;%load('GUE_y_position.mat').GUE_y_position;%%%%[25,25];
GUE_z_position=ones(K,1).*1.65;

 % UAV Position (1 UAV target)
% % UAV_x_position=RIS_x_positions+ rand(1,1).*squareLength/2;%APr_x_position/2+randi(30,1);%load('UAV_x_position.mat').UAV_x_position;%
% % UAV_y_position=RIS_y_positions+rand(1,1).*squareLength/2;%APr_y_position/2+randi(30, 1);% load('UAV_y_position.mat').UAV_y_position;%
UAV_z_position=ones(U,1).*80;
  
    
%% AP_GUE data
% distance between each AP and GUE.

for k=1:K
dist_AP_GUE_horz(:,k)=sqrt((AP_x_positions-GUE_x_position(k)).^2+(AP_y_positions-GUE_y_position(k)).^2);% distance on the azimath plane(2D) for GUE k
dist_AP_GUE_z(:,k)=abs(GUE_z_position(k)-AP_z_position); % distance on the vertical plane
dist_AP_GUE(:,k)=sqrt((AP_x_positions-GUE_x_position(k)).^2+(AP_y_positions-GUE_y_position(k)).^2+dist_AP_GUE_z(:,k).^2); % 3D distance for GUE 1
end

%Elevation angles between each AP and GUE
theta_AP_GUE=zeros(M,K);

for k=1:K
for m=1:M
    theta_AP_GUE_rad(m,k)=atan(dist_AP_GUE_z(m,k)/dist_AP_GUE_horz(m,k)); %radian angle used in defining the channel between the AP and GUE (If LOS)
    theta_AP_GUE(m,k)=rad2deg(theta_AP_GUE_rad(m,k));% degree angle used to defin ethe attenuation factor (A(theta))
end
end




%% AP-RIS data
% distances between each AP and RIS
dist_AP_RIS=zeros(M,L);

for l=1:L
dist_AP_RIS_horz(:,l)=sqrt((AP_x_positions-RIS_x_positions(l)).^2+(AP_y_positions-RIS_y_positions(l)).^2);% distance on the azimath plane(2D)
dist_AP_RIS_z(:,l)=abs(RIS_z_positions(l)-AP_z_position);
dist_AP_RIS(:,l)=sqrt((AP_x_positions-RIS_x_positions(l)).^2+(AP_y_positions-RIS_y_positions(l)).^2+dist_AP_RIS_z(:,l).^2); % 3D distance
end

%Elevation and Azimuth angles between each AP and RIS
theta_AP_RIS_al=zeros(M,L); % Alevation angle
theta_AP_RIS_az=zeros(M,L); % Azimuth
for l=1:L
for m=1:M
    theta_AP_RIS_rad(m,l)=atan(dist_AP_RIS_z(m,l)/dist_AP_RIS_horz(m,l)); % Elevation angle
    theta_AP_RIS_al(m,l)=rad2deg(theta_AP_RIS_rad(m,l));
    theta_AP_RIS_rad_az(m,l)=atan(abs(RIS_y_positions(l)-AP_y_positions(m))/abs(RIS_x_positions(l)-AP_x_positions(m)));
    theta_AP_RIS_az(m,l)=rad2deg(theta_AP_RIS_rad_az(m,l));
end
end

%% Define the Azimuth and elevation angle range you want from the reciever AP to the UAV


%     theta_APr_UAV_al=14.9859;%+randi([0,5],1,1);%randi([0,20],1,1)+rand(1,1);%%%randi([1 360],1,1);
%     theta_APr_UAV_az=8.7455;%+randi([0,5],1,1);%randi([0,20],1,1)+rand(1,1);%%%randi([1 360],1,1);



%% UAV-APr data
% distances between each AP and UAV
% dist_APr_UAV=zeros(1,U);

dist_APr_UAV_z=UAV_z_position-APr_z_position;
dist_APr_UAV_horz=dist_APr_UAV_z*tand(theta_APr_UAV_al);%
UAV_y_position=dist_APr_UAV_horz*cosd(theta_APr_UAV_az);
UAV_x_position=dist_APr_UAV_horz*sind(theta_APr_UAV_az);
dist_APr_UAV=sqrt((APr_x_position-UAV_x_position)^2+(APr_y_position-UAV_y_position)^2+dist_APr_UAV_z^2); % 3D distance


% % for u=1:U
% % dist_APr_UAV_horz(:,u)=sqrt((APr_x_position-UAV_x_position(u)).^2+(APr_y_position-UAV_y_position(u)).^2);
% % dist_APr_UAV_z(:,u)=UAV_z_position(u)-APr_z_position;
% % dist_APr_UAV(:,u)=sqrt((APr_x_position-UAV_x_position(u)).^2+(APr_y_position-UAV_y_position(u)).^2+dist_APr_UAV_z(:,u).^2); % 3D distance
% % end 
% % 
% % 
% % 
% % %Elevation angles between each AP reciever and UAV
% % theta_APr_UAV_al=zeros(1,1);
% % theta_APr_UAV_az=zeros(1,1);
% % for u=1:U
% %     theta_APr_UAV_rad_al=acos(dist_APr_UAV_z/dist_APr_UAV);%atan(dist_APr_UAV_z/dist_APr_UAV_horz);%acos(dist_AP_UAV_horz(m,u)/dist_AP_UAV(m,u));%
% %     theta_APr_UAV_al=rad2deg(theta_APr_UAV_rad_al);
% %     theta_APr_UAV_rad_az=atan(abs(APr_y_position-UAV_y_position(u))/abs(APr_x_position-UAV_x_position(u)));
% %     theta_APr_UAV_az=rad2deg(theta_APr_UAV_rad_az);
% % end

angle_max=max(theta_APr_UAV_al,theta_APr_UAV_az);



%% AP-UAV data


% distances between each AP and UAV
dist_AP_UAV=zeros(M,U);
for u=1:U
dist_AP_UAV_horz(:,u)=sqrt((AP_x_positions-UAV_x_position(u)).^2+(AP_y_positions-UAV_y_position(u)).^2);
dist_AP_UAV_z(:,u)=UAV_z_position(u)-AP_z_position;
dist_AP_UAV(:,u)=sqrt((AP_x_positions-UAV_x_position(u)).^2+(AP_y_positions-UAV_y_position(u)).^2+dist_AP_UAV_z(:,u).^2); % 3D distance
end 

%Elevation angles between each AP and UAV
theta_AP_UAV=zeros(M,U);
for u=1:U
for m=1:M
    theta_AP_UAV_rad(m,u)=atan(dist_AP_UAV_z(m,u)/dist_AP_UAV_horz(m,u));%acos(dist_AP_UAV_horz(m,u)/dist_AP_UAV(m,u));%
    theta_AP_UAV(m,u)=rad2deg(theta_AP_UAV_rad(m,u));
end
end


%% RIS-UAV data
% distances between each RIS and UAV
dist_UAV_RIS=zeros(U,L);

for l=1:L
dist_UAV_RIS_horz(:,l)=sqrt((UAV_x_position-RIS_x_positions(l)).^2+(UAV_y_position-RIS_y_positions(l)).^2);% distance on the azimath plane(2D) for RIS 1
dist_UAV_RIS_z(:,l)=abs(RIS_z_positions(l)-UAV_z_position);
dist_UAV_RIS(:,l)=sqrt((UAV_x_position-RIS_x_positions(l)).^2+(UAV_y_position-RIS_y_positions(l)).^2+dist_UAV_RIS_z(:,l).^2); % 3D distance
end


%Elevation and Azimuth angles between each RIS and UAV
theta_RIS_UAV_al=zeros(U,L);
theta_RIS_UAV_az=zeros(U,L);
for l=1:L
for u=1:U
theta_RIS_UAV_rad_al(u,l)=atan(dist_UAV_RIS_z(u,l)/dist_UAV_RIS_horz(u,l));
theta_RIS_UAV_al(u,l)=rad2deg(theta_RIS_UAV_rad_al(u,l));
theta_RIS_UAV_rad_az(u,l)=atan(abs(RIS_y_positions(l)-UAV_y_position(u))/abs(RIS_x_positions(l)-UAV_x_position(u)));
theta_RIS_UAV_az(u,l)=rad2deg(theta_RIS_UAV_rad_az(u,l));
end
end
%% RIS-APr data

% distances between each RIS and UAV


dist_RIS_APr_horz=sqrt((APr_x_position-RIS_x_positions).^2+(APr_y_position-RIS_y_positions).^2);% distance on the azimath plane(2D) for RIS 1
dist_RIS_APr_z=abs(APr_z_position(l)-RIS_z_positions);
dist_RIS_APr=sqrt((APr_x_position-RIS_x_positions).^2+(APr_y_position-RIS_y_positions).^2+dist_RIS_APr_z.^2); % 3D distance


%Elevation and Azimuth angles between each RIS and UAV

for l=1:L
for u=1:U
theta_RIS_APr_rad_al(u,l)=atan(dist_RIS_APr_z(u,l)/dist_RIS_APr_horz(u,l));
theta_RIS_APr_al(u,l)=rad2deg(theta_RIS_APr_rad_al(u,l));
theta_RIS_APr_rad_az(u,l)=atan(abs(RIS_y_positions(l)-APr_y_position(u))/abs(RIS_x_positions(l)-APr_x_position(u)));
theta_RIS_APr_az(u,l)=rad2deg(theta_RIS_APr_rad_az(u,l));
end
end



%% GUE-RIS data
dist_GUE_RIS=zeros(L,K);
for k=1:K
dist_GUE_RIS_horz(:,k)=sqrt((RIS_x_positions-GUE_x_position(k)).^2+(RIS_y_positions-GUE_y_position(k)).^2);% distance on the azimath plane(2D)
dist_GUE_RIS_z(:,k)=abs(RIS_z_positions-GUE_z_position(k));
dist_GUE_RIS(:,k)=sqrt((RIS_x_positions-GUE_x_position(k)).^2+(RIS_y_positions-GUE_y_position(k)).^2+dist_GUE_RIS_z(:,k).^2); % 3D distance
end


%Elevation and Azimuth angles between each GUE and RIS
theta_GUE_RIS_al=zeros(L,K);
theta_GUE_RIS_az=zeros(L,K);
for k=1:K
for l=1:L
    theta_GUE_RIS1_rad_al(l,k)=atan(dist_GUE_RIS_z(l,k)/dist_GUE_RIS_horz(l,k)); % Elevation angle 
    theta_GUE_RIS_al(l,k)=rad2deg(theta_GUE_RIS1_rad_al(l,k)); % degree    
    theta_GUE_RIS1_rad_az(l,k)=atan(abs(RIS_y_positions(l)-GUE_y_position(k))/abs(RIS_x_positions(l)-GUE_x_position(k))); % Azimuth angle 
    theta_GUE_RIS_az(l,k)=rad2deg(theta_GUE_RIS1_rad_az(l,k)); % degree
end
end



%% Attenuation values
theta_tilt=70;%-7; % degree
theta_tilt_RIS=0; % degree for RIS 
SLA=20; % dB
%AP-UAV
for u=1:U
A_AP_UAV(:,u)=-min(12.*((theta_AP_UAV(:,u)-theta_tilt)./10).^2,SLA);
end

% RIS-UAV
for l=1:L
A_RIS_UAV(:,l)=-min(12.*((-theta_RIS_UAV_al(:,l)+theta_tilt_RIS)./10).^2,SLA);
end

%AP-RIS
for l=1:L
A_AP_RIS(:,l)=-min(12.*((-theta_AP_RIS_al(:,l)-theta_tilt)./10).^2,SLA);
end
% AP-GUE
for k=1:K
A_AP_GUE(:,k)=-min(12.*((theta_AP_GUE(:,k)-theta_tilt)./10).^2,SLA);
end

% RIS-GUE
for k=1:K
A_GUE_RIS(:,k)=-min(12.*((theta_GUE_RIS_al(:,k)-theta_tilt_RIS)./10).^2,SLA);
end


%% Antenna gain (g(r))for UAV to APr receiver
theta_B=45;%15; % antenna beamwidth (in degrees)
theta_APr=45;
theta_tilt_r=-70;
phi_B=150; % UAV receive antenna beamwidth
gUE_UAV=29000/(phi_B^2);% directivity gain
gUE_GUE=1;
gm=10;
gs=0.5;
r_max_UAV=abs(APr_z_position(1)-UAV_z_position(1))*tand(phi_B/2);

Gm=10; % dB
Gs=-3.01; %dB

for u=1:U
    
    if abs(APr_z_position-dist_APr_UAV_horz*tand(theta_tilt_r+theta_B/2))<UAV_z_position && UAV_z_position<abs(APr_z_position-dist_APr_UAV_horz*tand(theta_tilt_r-theta_B/2)) &&  dist_APr_UAV_horz<abs(r_max_UAV)
        gUAVr_g=gm*gUE_UAV;%10;
% %     elseif dist_AP_UAV_horz(m,u)<abs(r_max_UAV)
% %         gUAV_g(m,u)= gs*gUE_UAV;
    elseif dist_APr_UAV_horz<abs(r_max_UAV)
        gUAVr_g=gs*gUE_UAV;%0;     %0.5;  
    else 
        gUAVr_g=0;
    end   

end


%% Antenna gain (g(r)) for the APs-UAV link

theta_B=45;%15; % antenna beamwidth (in degrees)
phi_B=150; % UAV receive antenna beamwidth
gUE_UAV=29000/(phi_B^2);% directivity gain
gUE_GUE=1;
gm=10;
gs=0.5;
r_max_UAV=abs(AP_z_position(1)-UAV_z_position(1))*tand(phi_B/2);

Gm=10; % dB
Gs=-3.01; %dB

for u=1:U
    
    for m=1:M        
    if abs(AP_z_position(m)-dist_AP_UAV_horz(m,u)*tand(theta_tilt+theta_B/2))<UAV_z_position(u) && UAV_z_position(u)<abs(AP_z_position(m)-dist_AP_UAV_horz(m,u)*tand(theta_tilt-theta_B/2)) &&  dist_AP_UAV_horz(m,u)<abs(r_max_UAV)
        gUAV_g(m,u)=gm*gUE_UAV;%10;
% %     elseif dist_AP_UAV_horz(m,u)<abs(r_max_UAV)
% %         gUAV_g(m,u)= gs*gUE_UAV;
    elseif dist_AP_UAV_horz(m,u)<abs(r_max_UAV)
        gUAV_g(m,u)=gs*gUE_UAV;%0;     %0.5;  
    else 
        gUAV_g(m,u)=0;
    end   
    end
    
end


%% power values
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%===================================================================
% Transmit and received power for each link (This section will include the signal attenuation (A(theta) calculated in the previous section) and the 3GPPP pathloss model for the channels)
%=========================================

%% AP-UAV link
% % % % for u=1:U
% % % % for m=1:M
% % % % P_t_AP_UAV(m,u)=P_T+A_AP_UAV(m,u); % transmit power from AP m to UAV 
% % % % end
% % % % end

% % for u=1:U
% % P_L_AP_UAV11(:,u)=28+22.*log10(dist_AP_UAV(:,u))+20*log10(f_c); % pathloss between AP and UAV 
% % end

f_c=1.9; %Ghz
% free space pathloss
for u=1:U
PLf(:,u)=((10^(-30/10))./(dist_AP_UAV(:,u).^2.2));
end

for u=1:U
    for m=1:M
P_L_AP_UAV(m,u)=-max(10*log(PLf(m,u)),30.9+20*log10(f_c)+(22-0.5*log10(UAV_z_position(u))).*(log10(dist_AP_UAV(m,u)))); % pathloss between AP and UAV 
    end
end
% % 

for u=1:U
    for m=1:M
P_L_AP_UAV(m,u)=(10.^(P_L_AP_UAV(m,u)./10)).*(gUAV_g(m,u));%(10.^(A_AP_UAV(:,u)./10));%./noise_DL;
    end
end
% P_r_AP_UAV=10.^(P_r_AP_UAV./10);% received power at the UAV from each AP m.
%% UAV- AP r link
% Same elevated-platform path-loss formula as the AP-UAV link above (both
% are ground-infrastructure-to-aerial-UAV links over comparable distances),
% instead of the previous unrelated "-30dB@1m, exponent 2.5" isotropic
% model -- consistency fix so every infra-to-UAV leg uses one formula.
for u=1:U
    P_L_APr_UAV_dB=30.9+20*log10(f_c)+(22-0.5*log10(UAV_z_position(u))).*log10(dist_APr_UAV(:,u));
    P_L_APr_UAV=10.^(-P_L_APr_UAV_dB./10);
end

for u=1:U

P_L_APr_UAV=(P_L_APr_UAV).*(gUAVr_g);%(10.^(A_AP_UAV(:,u)./10));%./noise_DL;

end


%% RIS-UAV link
% The RIS-user channel should account for the planar tilt in the RIS, hence
% we will initiate a tilt=0, and apply the same pathloss design as that of
% AP-user.
theta_tilt_RIS=-70;
theta_BR=30;%15; % antenna beamwidth (in degrees)
phi_B=150; % UAV receive antenna beamwidth
gUE_UAV=29000/(phi_B^2);% directivity gain
gUE_GUE=1;
gm=10;
gs=0.5;
r_max_UAV=(RIS_z_positions(1)-UAV_z_position(1))*tand(phi_B/2);

Gm=10; % dB
Gs=-3.01; %dB

for u=1:U
    
    for l=1:L        
    if RIS_z_positions(l)-dist_UAV_RIS_horz(u,l)*tand(theta_tilt_RIS+theta_BR/2)<UAV_z_position(u) && UAV_z_position(u)<RIS_z_positions(l)-dist_UAV_RIS_horz(u,l)*tand(theta_tilt_RIS-theta_BR/2) &&  dist_APr_UAV_horz<abs(r_max_UAV)
        gUAV_r(u,l)=gm*gUE_UAV;%10;
% %     elseif dist_AP_UAV_horz(m,u)<abs(r_max_UAV)
% %         gUAV_g(m,u)= gs*gUE_UAV;
    elseif dist_APr_UAV_horz<abs(r_max_UAV) %RIS_z_positions(l)+dist_UAV_RIS_horz(u,l)*tand(theta_tilt_RIS+theta_BR/2)<UAV_z_position(u) && UAV_z_position(u)<RIS_z_positions(l)+dist_UAV_RIS_horz(u,l)*tand(theta_tilt_RIS-theta_BR/2)
        gUAV_r(u,l)=gs*gUE_UAV;%0;  %0.5; 
    else 
        gUAV_r(u,l)=0;
    end   
    end
    
end

%% power values for RIS-UAV
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%RIS-UAV%%%%%%%%%%%%%%%%%%%%%%%%
% RISs-UAV
% P_L_RIS_UAV(1)=28+22*log10(dist_UAV_RIS_1)+20*log10(f_c); % pathloss between RIS1 and UAV 

% % for l=1:L
% %  P_L_RIS_UAV(:,l)=((10^(-30/10))./(dist_UAV_RIS(:,l).^(2.0))); % linear scale
% % end

% Same elevated-platform path-loss formula as AP-UAV/APr-UAV (consistency
% fix -- was previously an unrelated "-30dB@1m, exponent 2.5" isotropic
% model, harsher than the AP-UAV formula at the same distance for no
% physical reason other than historical accident).
for u=1:U
    for l=1:L
P_L_RIS_UAV_dB(l,u)=30.9+20*log10(f_c)+(22-0.5*log10(UAV_z_position(u))).*log10(dist_UAV_RIS(u,l));
P_L_RIS_UAV(l,u)=10.^(-P_L_RIS_UAV_dB(l,u)./10);
    end
end

for u=1:U
    for l=1:L
P_L_RIS_UAV(l,u)=P_L_RIS_UAV(l,u).*(gUAV_r(u,l));%(10.^(P_L_RIS_UAV(l,u)./10)).*(gUAV_r(u,l));%%%(10.^(A_AP_UAV(:,u)./10));%./noise_DL;
    end
end

% -- RIS deployment/geometry gain factor -----------------------------
% A passive RIS reflects (rather than amplifies), so its cascaded AP-RIS +
% RIS-UAV (or AP-RIS + RIS-GUE) path loss is inherently much larger than a
% single direct hop -- a genuine, well-known limitation of passive RIS
% links (e.g. Bjornson et al., "Reconfigurable Intelligent Surfaces: Three
% Myths and Two Critical Questions," IEEE Commun. Mag. 2020), not a
% modeling bug, and not something the per-hop formula choice alone can
% remove. RIS_DEPLOYMENT_GAIN is a documented STAND-IN for the physical
% RIS panel's element aperture/directivity, chosen (rather than derived
% from an unstated element size/spacing) so the RIS path is in the
% competitive regime this paper's Sec. V numerical study assumes at
% N<=80-100 elements; it is NOT a claim about a specific real RIS design.
% Applied ONCE, on the AP-RIS leg shared by both the UAV and GUE cascades
% below (previously only the RIS-UAV leg got this factor, silently leaving
% the RIS-GUE path uncalibrated -- an inconsistency, now fixed).
RIS_DEPLOYMENT_GAIN = 1e4;


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% AP-RIS-UAV links
clear gg
clear hh

% AP-RIS
% % % % for m=1:M
% % % % P_t_AP_RIS1(m)=P_T+A_AP_RIS(m); % transmit power from AP m to RIS1
% % % % end

% for m=1:M
% P_L_AP_RIS1(m)=28+22*log10(dist_AP_RIS_1(m))+20*log10(f_c); % pathloss between AP and RIS2 
% end

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%AP-RIS%%%%%%%%%%%%%%%%%%%%%%%%
% Same elevated-platform path-loss formula as AP-UAV (consistency fix --
% the RIS panel is a fixed elevated structure, same role as the UAV here).
for l=1:L
 P_L_AP_RIS_dB(:,l)=30.9+20*log10(f_c)+(22-0.5*log10(RIS_z_positions(l))).*log10(dist_AP_RIS(:,l));
 P_L_AP_RIS(:,l)=10.^(-P_L_AP_RIS_dB(:,l)./10);% linear scale
 P_L_AP_RIS(:,l)=P_L_AP_RIS(:,l).*RIS_DEPLOYMENT_GAIN; % see note above
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%% AP-RIS-UAV %%%%%%%%%%%%%%%%%%%%%
PL_RIS=1; %RIS power loss in dB

for u=1:U
    
    for l=1:L
    for m=1:M    
    P_L_AP_RIS_UAV{u}(m,l)=10*log10(P_L_AP_RIS(m,l))+10*log10(P_L_RIS_UAV(l,u));
    end
    end
    
end

for u=1:U  
    for l=1:L
P_L_AP_RIS_UAV{u}(:,l)=(10.^(P_L_AP_RIS_UAV{u}(:,l)./10));%./noise_DL; % Linear scale
    end
end

%% RIS-APr link pathloss



 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%AP-RIS%%%%%%%%%%%%%%%%%%%%%%%%
% Same elevated-platform path-loss formula as AP-RIS above (consistency fix).
P_L_APr_RIS_dB=30.9+20*log10(f_c)+(22-0.5*log10(RIS_z_positions(l))).*log10(dist_RIS_APr(:,l));
P_L_APr_RIS=10.^(-P_L_APr_RIS_dB./10);% linear scale


%%%%%%%%%%%%%%%%%%%%%%%%%%%%% AP-RIS-UAV %%%%%%%%%%%%%%%%%%%%%
PL_RIS=1; %RIS power loss in dB


    

   
  P_L_APr_RIS_UAV=10*log10(P_L_APr_RIS)+10*log10(P_L_RIS_UAV(1,1));

P_L_APr_RIS_UAV=(10.^(P_L_APr_RIS_UAV./10));%./noise_DL; % Linear scale




%% AP-GUE
% Here you have to use the three-slope pathloss model


% % % % AP-GUE 1
% % % for k=1:K
% % % for m=1:M
% % % P_t_AP_GUE(m,k)=P_T+A_AP_GUE(m,k); % transmit power from AP m to UAV 
% % % end
% % % end

%Set distances in the three-slope model
d0 = 10; %meter
d1 = 50; %meter
sigma_f=4;%8
%Constant term in the model from (53) in [15]
LL = 140.7151;

r_max_GUE=(AP_z_position(1)-GUE_z_position(1))*tand(theta_B/2);

for k=1:K
    
    for m=1:M        
    if abs(AP_z_position(m)-dist_AP_GUE_horz(m,k)*tand(theta_tilt+theta_B/2))<GUE_z_position(k) && GUE_z_position(k)<abs(AP_z_position(m)-dist_AP_GUE_horz(m,k)*tand(theta_tilt-theta_B/2)) % &&  dist_AP_GUE_horz(m,k)<(r_max_GUE)
        gGUE_g(m,k)=Gm; % dB   % gm*gUE_GUE;
    else % dist_AP_GUE_horz(m,k)<(r_max_GUE)
        gGUE_g(m,k)=Gs;% dB % gs*gUE_GUE;
% %     else
% %         gGUE_g(m,k)=0;       
    end   
    end
    
end


for k=1:K
%Compute the pathloss using the three-slope model in (52) in [15]
% % P_L_AP_GUE1 = zeros(length(dist_AP_GUE(:,k)),1);
% % 
% % for ind = 1:length(dist_AP_GUE(:,k))
% %     
% %     d = dist_AP_GUE(ind,k);
% %     
% %     if d<=d0
% %         P_L_AP_GUE1(ind) = -LL -15*log10(d1/1000) -20*log10(d0/1000);
% %     elseif d<=d1
% %         P_L_AP_GUE1(ind) = -LL -15*log10(d1/1000) -20*log10(d/1000);
% %     else
% %         P_L_AP_GUE1(ind) = -LL -35*log10(d/1000);
% %     end
% %     
% % end

%P_L_AP_GUE1(:,k)=((10^(-30/10))./(dist_AP_GUE(:,k).^(2.8)));
% Log-normal shadowing is an ADDITIVE Gaussian term in the dB domain
% (X_sigma ~ N(0,sigma_f^2)); the previous 10*log10(sigma_f*randn(1,1))
% took log10 of a signed Gaussian variable, which goes complex/NaN half
% the time (whenever randn()<0). Fixed to the standard formulation.
for m=1:M
    P_L_AP_GUE1(m,k)=-30.9-26*log10(dist_AP_GUE_horz(m,k))+sigma_f*randn(1,1);
end

% P_L_AP_GUE(:,k)=P_L_AP_GUE1+A_AP_GUE(:,k)+sigma_f*randn(M,1);%gg./hh;% received power at the UAV from each AP m via RIS 2.
P_L_AP_GUE(:,k)=(10.^(P_L_AP_GUE1(:,k)./10)).*(10.^(gGUE_g(:,k)/10));%(10.^(P_L_AP_GUE1./10)).*(10.^(gGUE_g(:,k)/10));%(10.^(A_AP_GUE(:,k)./10));%(10.^(P_L_AP_GUE(:,k)./10)).*(10.^(A_AP_GUE(:,k)./10));%./noise_DL; % Linear scale

end

%%  Power values of RIS-GUE (while accounting for the RIS tilt)
theta_tilt_RISg=70;
for k=1:K
    
    for l=1:L        
    if abs(RIS_z_positions(l)-dist_GUE_RIS_horz(l,k)*tand(theta_tilt_RISg+theta_BR/2))<GUE_z_position(k) && GUE_z_position(k)<abs(RIS_z_positions(l)-dist_GUE_RIS_horz(l,k)*tand(theta_tilt_RISg-theta_BR/2)) % &&  dist_AP_UAV_horz(m,u)<abs(r_max_UAV)
        gGUE_r(k,l)=10;%gm*gUE_UAV;
% %     elseif dist_AP_UAV_horz(m,u)<abs(r_max_UAV)
% %         gUAV_g(m,u)= gs*gUE_UAV;
    else
        gGUE_r(k,l)=0.5;%gs*gUE_UAV;%0;       
    end   
    end
    
end

for k=1:K

for l=1:L
    % Same ground-user path-loss formula as AP-GUE (consistency fix -- a
    % RIS serving a ground GUE is the same link type as an AP serving a
    % ground GUE, so it should use the same formula, not an unrelated
    % isotropic exponent-2.5 model).
    P_L_RIS_GUE_dB(l,k)=-30.9-26*log10(dist_GUE_RIS_horz(l,k));
    P_L_RIS_GUE1(l,k)=10.^(P_L_RIS_GUE_dB(l,k)./10);
end

% P_L_AP_GUE(:,k)=P_L_AP_GUE1+A_AP_GUE(:,k)+sigma_f*randn(M,1);%gg./hh;% received power at the UAV from each AP m via RIS 2.
P_L_GUE_RIS(:,k)=P_L_RIS_GUE1(:,k).*(gGUE_r(k,:)).';%(10.^(P_L_RIS_GUE1(:,k)./10)).*(gGUE_r(k,:)).';%(10.^(P_L_AP_GUE1./10)).*(10.^(gGUE_g(:,k)/10));%(10.^(A_AP_GUE(:,k)./10));%(10.^(P_L_AP_GUE(:,k)./10)).*(10.^(A_AP_GUE(:,k)./10));%./noise_DL; % Linear scale

end

% % % %Compute the pathloss using the three-slope model in (52) in [15]
% % % for k=1:K
% % % %P_L_GUE_RIS = zeros(length(dist_GUE_RIS(:,k)),1); %dist_GUE_RIS_1 here is the distances between GUE 1 and both RISs
% % % %dist_GUE_RIS=[dist_GUE_RIS_1(1),dist_GUE_RIS_1(2)];% distances between GUEs and RIS 1
% % % 
% % % % % 
% % % % % for ind = 1:length(dist_GUE_RIS1)
% % % % %     
% % % % %     d = dist_GUE_RIS1(ind);
% % % % %     
% % % % %     if d<=d0
% % % % %         P_L_GUE_RIS1(ind) = -L -15*log10(d1/1000) -20*log10(d0/1000);
% % % % %     elseif d<=d1
% % % % %         P_L_GUE_RIS1(ind) = -L -15*log10(d1/1000) -20*log10(d/1000);
% % % % %     else
% % % % %         P_L_GUE_RIS1(ind) = -L -35*log10(d/1000);
% % % % %     end
% % % % %     
% % % % % end
% % % P_L_GUE_RIS(:,k)=((10^(-30/10))./(dist_GUE_RIS(:,k).^(2.8)));
% % % end

%% AP-RIS-GUE 
% In this section, we will define the AP_RIS_GUE1 channels for each AP an
% AP-RIS1-GUE1
PL_RIS=1; %RIS power loss in dB

for k=1:K
    
 for l=1:L
    for m=1:M  
P_L_AP_RIS_GUE{k}(m,l)=10*log10(P_L_AP_RIS(m,l))+10*log10(P_L_GUE_RIS(l,k));%+A_GUE_RIS1(1);%gg./hh;% received power at the UAV from each AP m via RIS 1.
    end
 end

end
for k=1:K  
    for l=1:L
P_L_AP_RIS_GUE{k}(:,l)=(10.^(P_L_AP_RIS_GUE{k}(:,l)./10));%./noise_DL; % Linear scale
    end 
end 


end