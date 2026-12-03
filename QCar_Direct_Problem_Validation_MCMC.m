clc;
clear;
close all;

%% 1. CONFIGURACAO DO ENSAIO A VALIDAR
arquivo_experimento = 'dataexpert_zigzag14.mat';
arquivo_estatico = 'dataexpert_estatico.mat';
t_metricas_inicio = 4.0;   % [s]
t_metricas_fim = Inf;       % [s]; Inf = ate o fim
usar_filtro = true;
ordem_filtro = 2;
frequencia_corte_normalizada = 0.1;
ganho_direcao_graus = 30;

%% 2. PARAMETROS ESTIMADOS POR MCMC
% 'zigzag1' = estimativas obtidas no primeiro experimento do artigo
% 'zigzag2' = estimativas obtidas no segundo experimento do artigo

% Dados experimentais Zigzag 2 - Zigzag 1 no artigo
p2 = [0.0414844727; 5.0045820653; 3.8753866760];
    
% Dados experimentais Zigzag 17 - Zigzag 2 no artigo
p17 = [0.0355090657; 4.7575770357; 3.1562349367];
   
p = (p2+p17)/2;

%% 3. PARAMETROS FIXOS DO MODELO
par.m = 2.8;       % [kg]
par.L = 0.256;     % [m]
par.a2 = 0.134;    % [m]
par.a1 = par.L - par.a2;
par.Iz = p(1);
par.Calfa1 = p(2);
par.Calfa2 = p(3);

fprintf('\n============================================\n');
fprintf('PROBLEMA DIRETO - VALIDACAO DOS PARAMETROS\n');
fprintf('============================================\n');
fprintf('Conjunto de parametros: média dos resultados \n');
fprintf('Iz       = %.10f kg.m^2\n', p(1));
fprintf('Calfa1   = %.10f N/rad\n', p(2));
fprintf('Calfa2   = %.10f N/rad\n', p(3));

%% 4. CARREGAMENTO DOS DADOS
if ~isfile(arquivo_experimento)
    error('Arquivo experimental nao encontrado: %s', arquivo_experimento);
end
S = load(arquivo_experimento);
if isfield(S,'data')
    data = S.data;
else
    error('O arquivo experimental deve conter a variavel "data".');
end

if ~isfile(arquivo_estatico)
    error('Arquivo estatico nao encontrado: %s', arquivo_estatico);
end
Sest = load(arquivo_estatico);
if isfield(Sest,'data_est')
    data_est = Sest.data_est;
else
    error('O arquivo estatico deve conter a variavel "data_est".');
end

if size(data,1) < 5
    error('A variavel data deve conter pelo menos 5 linhas.');
end

t = data(1,:);
dir = deg2rad(ganho_direcao_graus).*data(2,:);
ay = data(3,:) - mean(data_est(3,:));
wz = data(4,:);
vx = data(5,:);

if any(~isfinite(t)) || any(~isfinite(dir)) || ...
   any(~isfinite(ay)) || any(~isfinite(wz)) || any(~isfinite(vx))
    error('Existem NaN ou Inf nos dados experimentais.');
end
if any(diff(t) <= 0)
    error('O vetor de tempo deve ser estritamente crescente.');
end

h = mean(diff(t));
if max(abs(diff(t)-h)) > 1e-3*h
    warning('A amostragem nao parece uniforme. O RK4 usa passo constante medio.');
end
N = length(t);
par.vx = mean(vx);

%% 5. PRE-PROCESSAMENTO DOS SINAIS
if usar_filtro
    [num,den] = butter(ordem_filtro,frequencia_corte_normalizada);
    ayf = filter(num,den,ay);
    wzf = filter(num,den,wz);
else
    ayf = ay;
    wzf = wz;
end

%% 6. SIMULACAO DO PROBLEMA DIRETO
% Condicao inicial consistente com o codigo de identificacao
x0 = [0; wzf(1); 0];
Xsim = RK4(dir,p,par,h,x0);
Ysim = h_lat(Xsim,dir,p,par);
ay_sim = Ysim(1,:);
wz_sim = Ysim(2,:);

%% 7. SELECAO DO INTERVALO PARA AVALIACAO
idx = (t >= t_metricas_inicio) & (t <= t_metricas_fim);
if ~any(idx)
    error('A janela escolhida para as metricas nao contem amostras.');
end

t_eval = t(idx);
ay_meas_eval = ayf(idx);
wz_meas_eval = wzf(idx);
ay_sim_eval = ay_sim(idx);
wz_sim_eval = wz_sim(idx);

%% 8. METRICAS DE DESEMPENHO
res_ay = ay_meas_eval - ay_sim_eval;
res_wz = wz_meas_eval - wz_sim_eval;
RMSE_ay = sqrt(mean(res_ay.^2));
RMSE_wz = sqrt(mean(res_wz.^2));

SST_ay = sum((ay_meas_eval-mean(ay_meas_eval)).^2);
SST_wz = sum((wz_meas_eval-mean(wz_meas_eval)).^2);
if SST_ay > 0
    R2_ay = 1 - sum(res_ay.^2)/SST_ay;
else
    R2_ay = NaN;
end
if SST_wz > 0
    R2_wz = 1 - sum(res_wz.^2)/SST_wz;
else
    R2_wz = NaN;
end

fprintf('\n============================================\n');
fprintf('RESULTADOS DA VALIDACAO\n');
fprintf('============================================\n');
fprintf('Arquivo: %s\n',arquivo_experimento);
fprintf('Amostras totais: %d\n',N);
fprintf('Intervalo avaliado: %.3f a %.3f s\n',t_eval(1),t_eval(end));
fprintf('Velocidade longitudinal media: %.4f m/s\n',par.vx);
fprintf('\nAceleracao lateral:\n');
fprintf('RMSE = %.6f m/s^2\n',RMSE_ay);
fprintf('R2   = %.6f\n',R2_ay);
fprintf('\nVelocidade de guinada:\n');
fprintf('RMSE = %.6f rad/s\n',RMSE_wz);
fprintf('R2   = %.6f\n',R2_wz);

%% 9. GRAFICOS DOS SINAIS DE ENTRADA
figure('Name','Entradas experimentais');
subplot(2,1,1);
plot(t,dir,'b','LineWidth',1);
xlabel('Time (s)'); ylabel('\delta (rad)');
title('Experimental steering angle'); grid on;
subplot(2,1,2);
plot(t,vx,'b','LineWidth',1);
xlabel('Time (s)'); ylabel('v_x (m/s)');
title('Experimental longitudinal velocity'); grid on;

%% 10. COMPARACAO ENTRE MEDICOES E MODELO
figure('Name','Validacao - respostas');
subplot(2,1,1);
plot(t_eval,ay_meas_eval,'b','LineWidth',1); hold on;
plot(t_eval,ay_sim_eval,'r--','LineWidth',1.5);
xlabel('Time (s)'); ylabel('a_y (m/s^2)');
legend('Measured','Direct model','Location','best');
%title(sprintf('Lateral acceleration: RMSE = %.4f, R^2 = %.4f',RMSE_ay,R2_ay));
grid on;
subplot(2,1,2);
plot(t_eval,wz_meas_eval,'b','LineWidth',1); hold on;
plot(t_eval,wz_sim_eval,'r--','LineWidth',1.5);
xlabel('Time (s)'); ylabel('\omega_z (rad/s)');
legend('Measured','Direct model','Location','best');
%title(sprintf('Yaw rate: RMSE = %.4f, R^2 = %.4f',RMSE_wz,R2_wz));
grid on;

%% 11. RESIDUOS
figure('Name','Residuos');
subplot(2,1,1);
plot(t_eval,res_ay,'k');
xlabel('Time (s)'); ylabel('a_y residual (m/s^2)');
title('Lateral acceleration residual'); grid on;
subplot(2,1,2);
plot(t_eval,res_wz,'k');
xlabel('Time (s)'); ylabel('\omega_z residual (rad/s)');
title('Yaw rate residual'); grid on;

%% 12. SALVAR RESULTADOS
resultados.parametros = p;
resultados.arquivo_experimento = arquivo_experimento;
resultados.t = t;
resultados.t_avaliacao = t_eval;
resultados.ay_medida = ayf;
resultados.wz_medido = wzf;
resultados.ay_simulado = ay_sim;
resultados.wz_simulado = wz_sim;
resultados.residuo_ay = res_ay;
resultados.residuo_wz = res_wz;
resultados.RMSE_ay = RMSE_ay;
resultados.RMSE_wz = RMSE_wz;
resultados.R2_ay = R2_ay;
resultados.R2_wz = R2_wz;

%% 13. FUNCOES LOCAIS DO MODELO QCAR
function x = RK4(u,p,par,h,x0)
    N = length(u);
    nx = length(x0);
    x = zeros(nx,N);
    x(:,1) = x0;
    for k = 1:N-1
        uk = u(k);
        k1 = f_lat(x(:,k),uk,p,par);
        k2 = f_lat(x(:,k)+h*k1/2,uk,p,par);
        k3 = f_lat(x(:,k)+h*k2/2,uk,p,par);
        k4 = f_lat(x(:,k)+h*k3,uk,p,par);
        x(:,k+1) = x(:,k)+h/6*(k1+2*k2+2*k3+k4);
    end
end

function dx = f_lat(x,delta,p,par)
    vy = x(1);
    wz = x(2);
    Iz = p(1);
    Calfa1 = p(2);
    Calfa2 = p(3);
    m = par.m;
    a1 = par.a1;
    a2 = par.a2;
    vx = par.vx;
    betaf = (vy+a1*wz)/vx;
    betar = (vy-a2*wz)/vx;
    alfaf = betaf-delta;
    alfar = betar;
    Fy1 = -Calfa1*alfaf;
    Fy2 = -Calfa2*alfar;
    vy_dot = (Fy1+Fy2-m*wz*vx)/m;
    wz_dot = (a1*Fy1-a2*Fy2)/Iz;
    psi_dot = wz;
    dx = [vy_dot;wz_dot;psi_dot];
end

function y_modelo = h_lat(x,u,p,par)
    vy = x(1,:);
    wz = x(2,:);
    Calfa1 = p(2);
    Calfa2 = p(3);
    m = par.m;
    a1 = par.a1;
    a2 = par.a2;
    vx = par.vx;
    betaf = (vy+a1*wz)/vx;
    betar = (vy-a2*wz)/vx;
    alfaf = betaf-u;
    alfar = betar;
    Fy1 = -Calfa1.*alfaf;
    Fy2 = -Calfa2.*alfar;
    ay = (Fy1+Fy2)/m;
    y_modelo = [ay;wz];
end
