%Determinar as constantes astrofisicas utilizadas
%Definir as condiçoes iniciais (t=0)
%Definir os parametros da simulaçao
%Apresentaçao dos resusltados
%Uso do modelo de oitmização de Range-Kutta


clc; clear; close all;

%Determinar as constantes astrofisicas utilizadas
mu=398600;              %Parametro gravitacional da Terra [km^3/s^2]
Re=6371;                %Raio da Terra [km]
J2=1.08262668e-3;       %Coeficiente do 2o harmonico zonal
w_earth=7.2921159e-5;   %Taxa de rotacao da Terra [rad/s]

%Definir as condições inicias (t=0)
alt_km=800;             %Altitude da ISS [km] (valor assumido) [160-2000]
inc=deg2rad(51.6);      %Inclinacao orbital [rad]
r0_mag=Re+alt_km;       %Raio orbital [km]
v0_mag=sqrt(mu/r0_mag); %Velocidade circular [km/s]

%Inicializar a localizaçao veotrial inicial da ISS
r0=[r0_mag; 0; 0];
v0=[0; v0_mag*cos(inc); v0_mag*sin(inc)];
Y0=[r0; v0];            

%Paramentos da simulação
t_total =6*3600;       %Tempo de simulação [s]
dt=10;                  %Passo da simulção [s]
t=0:dt:t_total;
N=length(t);

%Inicializaçao da matriz de propagaçao
Y=zeros(6, N);
Y(:,1)=Y0;

%Metodo de Integraçao numerica. Runge-Kutta de 4 ordem
for k=1:N-1
    k1=get_state_dot(Y(:,k), mu, Re, J2);
    k2=get_state_dot(Y(:,k)+k1*dt/2, mu, Re, J2);
    k3=get_state_dot(Y(:,k)+k2*dt/2, mu, Re, J2);
    k4=get_state_dot(Y(:,k)+k3*dt, mu, Re, J2);
    Y(:,k+1)=Y(:,k)+(dt/6)*(k1+2*k2+2*k3+k4); 
end

%Inicializar o valor das coordenadas para o Ground Track
lon=zeros(1, N);
lat=zeros(1, N);


%Transformaçao de Referenciais (ISS-terra)
for k =1:N
    theta=w_earth*t(k); %calculo do angulo ao longo do tempo 
    %(calcular o angulo da terra desde t=0)

    %Matriz de transformaçao
    R_z =[cos(theta)  sin(theta)  0;
         -sin(theta)  cos(theta)  0;
          0           0           1];
       
    r_ecef=R_z*Y(1:3, k);%Vetor posiçao na terra
    r_mag=norm(r_ecef); %Distancia do centro da terra ao ISS
    lat(k)=asin(r_ecef(3)/r_mag);         
    lon(k)=atan2(r_ecef(2),r_ecef(1));     
end

%conversao das coordenadas para graus 
lat_deg=rad2deg(lat);
lon_deg=rad2deg(lon);

% Correcao de continuidade para a representaçao grafica da longitude
for i=2:N
    if lon_deg(i)-lon_deg(i-1)>180
        lon_deg(i:end)=lon_deg(i:end)-360;
    elseif lon_deg(i)-lon_deg(i-1)<-180
        lon_deg(i:end)=lon_deg(i:end)+360;
    end
end
lon_deg=mod(lon_deg+180,360)-180; % Ajuste para impedir erros no grafico 

%Representaçao grafica 
figure('Name', 'ISS Flight Dynamics', 'Position', [100 100 1200 500]); 
subplot(1,2,1);
[Xe, Ye, Ze]=sphere(50);
surf(Xe*Re, Ye*Re, Ze*Re, 'EdgeColor', 'none', 'FaceColor', '[0.8 0.9 1]', 'FaceAlpha', 0.5);
hold on; axis equal; grid on; view(3);
title('Trajetoria ECI');
xlabel('X (km)'); ylabel('Y (km)'); zlabel('Z (km)');
plot3(Y(1,:), Y(2,:), Y(3,:), 'Color', [0.7 0.7 0.7], 'LineStyle', '--');
sat_3d=plot3(Y(1,1), Y(2,1), Y(3,1), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
subplot(1,2,2); %Grafico Ground-Track
geoscatter(lat_deg, lon_deg, 2, [0.7 0.7 0.7], 'filled'); hold on;
geobasemap('colorterrain');
title('Ground Track da ISS Animado');
sat_map=geoscatter(lat_deg(1), lon_deg(1), 60, 'ro', 'filled'); %criaçao do ponto 

%Definir a animaçao
passo_animacao = 30; 
for k = 1:passo_animacao:N
    set(sat_3d, 'XData', Y(1,k), 'YData', Y(2,k), 'ZData', Y(3,k)); %Atualizar as coordenadas X, Y, Z do ponto no referencial ECI
    set(sat_map, 'LatitudeData', lat_deg(k), 'LongitudeData', lon_deg(k));%Atualizar as coordenadas de Latitude e Longitude no mapa
    tempo_atual_horas=t(k) / 3600; %Atualizar o titulo global com o Relogio da Missao 
    sgtitle(sprintf('Tempo de Missao: %.2f Horas', tempo_atual_horas), 'FontSize', 14, 'FontWeight', 'bold');
    drawnow;
end

function state_dot=get_state_dot(Y, mu, Re, J2)
    % Extrai posicao e velocidade e guarda em vetores
    r_vec=Y(1:3);
    v_vec=Y(4:6);
    %Extraçao dos componentes escalares da posiçao XYZ
    x=r_vec(1); 
    y=r_vec(2); 
    z=r_vec(3);
    r=norm(r_vec); %Calculo da norma vetorial
    
    % Fator de perturbacao J2 em coordenadas cartesianas (cap 4)
    factor=(3/2)*J2*(Re/r)^2;%Calcula o fator de achatamento principal usando o coeficiente J2 e a razão do raio terrestre sobre a distância atual ao quadrado
    z2_r2=5*(z/r)^2; %Calcula um termo multiplicativo derivado matematicamente da latitude e inclinação, necessário para o eixo Z nas fórmulas J2
    
    % Aceleracoes 
    ax=-(mu*x/r^3)*(1-factor*(z2_r2-1));
    ay=-(mu*y/r^3)*(1-factor*(z2_r2-1));
    az=-(mu*z/r^3)*(1-factor*(z2_r2-3));
    a_vec=[ax; ay; az]; %Agrupa todas as aceleraçoes na  forma vetorial
    
    % Retorna derivadas do estado
    state_dot = [v_vec; a_vec];
end