rng('shuffle');
clc;
clear all;
close all;

% ======================================================================
% MCMC - ESTIMACAO DE Iz, Calfa1 e Calfa2
% QCar - Lateral Dynamics
% Dados experimentais
% Gaussian Prior
% Gaussian Proposal
% Metropolis-Hastings
% Algoritmo do Prof. Helcio R. B. Orlande adaptado por Igor L. Reinaldo
% ======================================================================


%% =========================================================
% 1. PARÂMETROS DO MODELO
% ==========================================================

par.m = 2.8;
par.L = 0.256;
par.a2 = 0.134;
par.a1 = par.L - par.a2;

% Chutes iniciais para os parametros
par.Iz = par.m*(0.2^2+0.3^2)/12;
par.Calfa1 = 7.75; % estimado experimentalmente em caso crítico de esterç.
par.Calfa2 = 7.75; % idem

%% =========================================================
% 2. DADOS EXPERIMENTAIS
% ==========================================================

% Dados do ensaio estatico
load dataexpert_estatico.mat

% Dados do ensaio de circulo
load dataexpert_zigzag2.mat

% ----------------------------------------------------------
% INTERVALO TEMPORAL UTILIZADO NA ESTIMACAO
% Altere estes dois valores para personalizar o trecho do ensaio.
% Exemplo: inicio em 4 s e utiliza o restante do experimento.
t_fit_start = 4.0;   % instante inicial [s]
t_fit_end   = Inf;   % instante final [s]; Inf = ate o fim
% ----------------------------------------------------------

% Extração e tratamento dos dados
t = data(1,:);
dir = deg2rad(30).*data(2,:);
ay = data(3,:) - mean(data_est(3,:));
wz = data(4,:);
vx = data(5,:);

[num,den] = butter(2,0.1);
ayf = filter(num,den,ay);
wzf = filter(num,den,wz);

ayf_est = filter(num,den,data_est(3,:));
wzf_est = filter(num,den,data_est(4,:));
sigma_ay = 10*std(ayf_est);
sigma_wz = 10*std(wzf_est);

fprintf('\n============================================\n');
fprintf('ESTIMATIVA DO RUIDO DE MEDICAO\n');
fprintf('============================================\n');
fprintf('sigma_ay = %.6f m/s^2\n',sigma_ay);
fprintf('sigma_wz = %.6f rad/s\n',sigma_wz);

% Intervalo de amostragem
h = t(2)-t(1);
N = length(t);

% Entradas experimentais
u = dir;

% Velocidade longitudinal media - simplificação do modelo!!
par.vx = mean(vx);

% Seleção das amostras utilizadas na função de custo.
% A filtragem foi realizada acima sobre o sinal completo; somente depois
% dela os dados são recortados para evitar reiniciar o filtro em t_fit_start.
idx_fit = find(t >= t_fit_start & t <= t_fit_end);
if isempty(idx_fit)
    error('O intervalo selecionado [%.3f, %.3f] s nao contem amostras.', ...
        t_fit_start, t_fit_end);
end

t_fit = t(idx_fit);
N_fit = numel(idx_fit);
Ymeas = [ayf(idx_fit); wzf(idx_fit)];

% Dimensões do problema e Condições iniciais
model.nx = 3;
model.ny = 2;
% IMPORTANTE: a simulação continua desde a primeira amostra do ensaio.
% Assim, o estado em t_fit_start é obtido pela integração desde t(1),
% e não imposto artificialmente como vy=0 nesse instante.
x0 = [0; wzf(1); 0];
p0 = [par.Iz; par.Calfa1; par.Calfa2];

fprintf('\nDados experimentais carregados\n');
fprintf('Numero total de amostras: %d\n',N);
fprintf('Intervalo utilizado na estimacao: %.3f a %.3f s\n', ...
    t_fit(1), t_fit(end));
fprintf('Numero de amostras utilizadas: %d\n',N_fit);
fprintf('Taxa de amostragem: %.6f s\n',h);
fprintf('Duracao total do ensaio: %.3f s\n',t(end));
fprintf('Velocidade longitudinal media: %.3f m/s\n',par.vx);


%% =========================================================
% 3. GRAFICOS DOS DADOS EXPERIMENTAIS
% ==========================================================

figure
subplot(2,1,1)
plot(t,u,'b');
hold on; xline(t_fit_start,'r--','Inicio da estimacao');
if isfinite(t_fit_end), xline(t_fit_end,'r--','Fim da estimacao'); end
xlabel('Time (s)');
ylabel('\delta (rad)');
title('Esterçamento experimental');
grid on;

subplot(2,1,2)
plot(t,vx,'b');
hold on; xline(t_fit_start,'r--');
if isfinite(t_fit_end), xline(t_fit_end,'r--'); end
xlabel('Time (s)');
ylabel('v_x (m/s)');
title('Velocidade longitudinal experimental');
grid on;

figure
subplot(2,1,1)
plot(t,ayf,'b');
hold on; xline(t_fit_start,'r--');
if isfinite(t_fit_end), xline(t_fit_end,'r--'); end
xlabel('Time (s)');
ylabel('a_y (m/s^2)');
title('Aceleracao lateral experimental');
grid on;

subplot(2,1,2)
plot(t,wzf,'b');
hold on; xline(t_fit_start,'r--');
if isfinite(t_fit_end), xline(t_fit_end,'r--'); end
xlabel('Time (s)');
ylabel('\omega_z (rad/s)');
title('Velocidade de guinada experimental');
grid on;


%% =========================================================
% 4. LIMITES FÍSICOS DOS PARAMETROS
% ==========================================================
Izmin = 0;
Izmax = Inf;
Calfa1min = 0;
Calfa1max = Inf;
Calfa2min = 0;
Calfa2max = Inf;

%% =========================================================
% 5. PRIOR GAUSSIANO DOS PARÂMETROS (TALVEZ TESTAR UNIFORME)
% ==========================================================

% Media do prior
% Ajuste conforme seu conhecimento previo

mu_p = p0;

% Desvios padrao do prior
sigma_p = 0.50*abs(p0);
Sigma_p = diag(sigma_p.^2);
Sigma_p_inv = diag(1./sigma_p.^2);

%% =========================================================
% 6. MODELO DE RUÍDO DAS MEDICOES
% ==========================================================

% Matriz de covariância das medições
R = diag([sigma_ay^2, sigma_wz^2]);
R_inv = diag(1./[sigma_ay^2, sigma_wz^2]);
% R_inv = eye(length(Ymeas(:,1))); % simplificação inicial
W_inv = kron(eye(N_fit),R_inv);

%% =========================================================
% 7. INICIAÇÃO DA CADEIA
% ==========================================================

pold = p0;
Xold = RK4(u,pold,par,h,x0,model.nx);
Yold = h_lat(Xold,u,pold,par);
erro_old = Yold(:,idx_fit)-Ymeas;
likeold = 0.5*erro_old(:)'*W_inv*erro_old(:);
dpold = pold-mu_p;
priorold = 0.5*dpold'*Sigma_p_inv*dpold;
postold = likeold+priorold;

%% =========================================================
% 8. METROPOLIS-HASTINGS
% ==========================================================

nstate = 50000; 
nburn = 25000; 

% Desvios padrao das propostas gaussianas (passeio aleatório)
wIz = 2e-4*abs(p0(1));
wCalfa1 = 2e-4*abs(p0(2));
wCalfa2 = 2e-4*abs(p0(3));

% Contagem de estados aceitos
cont = 1;

% Criação dos vetores de armazenamento
Izest = zeros(1,nstate);
Calfa1est = zeros(1,nstate);
Calfa2est = zeros(1,nstate);
posterior = zeros(1,nstate);
likelihood = zeros(1,nstate);
conta = zeros(1,nstate);

% Estado inicial
Izest(1) = pold(1);
Calfa1est(1) = pold(2);
Calfa2est(1) = pold(3);
posterior(1) = postold;
likelihood(1) = likeold;
conta(1) = cont;

%% =========================================================
% 9. LOOP MCMC
% ====================================  ======================
tic;
for nst = 2:nstate
    Iznew = pold(1)+randn*wIz;
    Calfa1new = pold(2)+randn*wCalfa1;
    Calfa2new = pold(3)+randn*wCalfa2;
    pnew = [Iznew; Calfa1new; Calfa2new];

    if Iznew > Izmin && Iznew < Izmax && ...
       Calfa1new > Calfa1min && Calfa1new < Calfa1max && ...
       Calfa2new > Calfa2min && Calfa2new < Calfa2max

        Xnew = RK4(u,pnew,par,h,x0,model.nx);
        Ynew = h_lat(Xnew,u,pnew,par);
        erro_new = Ynew(:,idx_fit)-Ymeas;
        likenew = 0.5*erro_new(:)'*W_inv*erro_new(:);
        dpnew = pnew-mu_p;
        priornew = 0.5*dpnew'*Sigma_p_inv*dpnew;
        postnew = likenew+priornew;

        % --------------------------------------------------
        % Criterio de Metropolis-Hastings
        % --------------------------------------------------

        if log(rand) < (-postnew+postold)
            pold = pnew;
            likeold = likenew;
            postold = postnew;
            cont = cont+1;
        end
    end

    % ------------------------------------------------------
    % Armazenamento dos resultados
    % ------------------------------------------------------

    Izest(nst) = pold(1);
    Calfa1est(nst) = pold(2);
    Calfa2est(nst) = pold(3);
    posterior(nst) = postold;
    likelihood(nst) = likeold;
    conta(nst) = cont;
    if mod(nst,100) == 0
        fprintf('Iteracao %d de %d | Aceitos: %d\n',...
            nst,nstate,cont);
        taxa_avg = cont*100/nst
        taxa_now = conta(nst)-conta(nst-1)
    end
end
tempo_total = toc;
tempo_total = tempo_total/3600;
fprintf('\nTempo de Simulação: %.2f h\n',tempo_total);

%% =========================================================
% 10. GRAFICOS DAS CADEIAS
% ==========================================================

figure
subplot(3,1,1)
plot(Izest);
xline(nburn,'y--');
xlabel('Estados da cadeia');
ylabel('I_z (kg m^2)');
grid on;

subplot(3,1,2)
plot(Calfa1est);
xline(nburn,'y--');
xlabel('Estados da cadeia');
ylabel('C_{\alpha 1}');
grid on;

subplot(3,1,3)
plot(Calfa2est);
xline(nburn,'y--');
xlabel('Estados da cadeia');
ylabel('C_{\alpha 2}');
grid on;

%% =========================================================
% 11. POSTERIOR, LH, ESTADOS ACUMULADOS E TAXA DE ACEITAÇÃO
% ==========================================================

figure
plot(posterior);
xlabel('Estados da cadeia');
ylabel('Negative log-posterior');
grid on;

figure
plot(likelihood);
xlabel('Estados da cadeia');
ylabel('Negative log-likelihood');
grid on;

figure
plot(conta);
xlabel('Estados da cadeia');
ylabel('Estados aceitos acumulados');
grid on;
taxa_aceitacao = 100*(cont-1)/(nstate-1);
fprintf('\nTaxa de aceitacao: %.2f %%\n',taxa_aceitacao);

%% =========================================================
% 12. DESCARTE DO BURN-IN
% ==========================================================

idx = (nburn+1):nstate;
Izest_post = Izest(idx);
Calfa1est_post = Calfa1est(idx);
Calfa2est_post = Calfa2est(idx);
p_post = [Izest_post;Calfa1est_post;Calfa2est_post];

%% =========================================================
% 13. ESTATÍSTICAS POSTERIORES
% ==========================================================

p_media = mean(p_post,2);
p_std = std(p_post,0,2);
p_IC95 = zeros(3,2);
for j = 1:3
    p_IC95(j,:) = prctile(p_post(j,:),[2.5 97.5]);
end
nomes = {'Iz';'Calfa1';'Calfa2'};
fprintf('\n========================================\n');
fprintf('RESULTADOS MCMC - DADOS EXPERIMENTAIS QCAR\n');
fprintf('========================================\n');

for j = 1:length(p0)
    fprintf('\nParametro: %s\n',nomes{j});
    fprintf('Media posterior: %.10f\n',p_media(j));
    fprintf('Desvio padrao posterior: %.10f\n',p_std(j));
    fprintf('IC 95%%: [%.10f, %.10f]\n',p_IC95(j,1),p_IC95(j,2));
end


%% =========================================================
% 14. ANÁLISE DE CORRELAÇÃO ENTRE DISTRIBUICOES POSTERIORES
% ==========================================================

figure
plot(Izest_post,Calfa1est_post,'.');
xlabel('I_z (kg m^2)');
ylabel('C_{\alpha 1}');
title('Posterior conjunta: Iz e Calfa1');
grid on;

figure
plot(Izest_post,Calfa2est_post,'.');
xlabel('I_z (kg m^2)');
ylabel('C_{\alpha 2}');
title('Posterior conjunta: Iz e Calfa2');
grid on;

figure
plot(Calfa1est_post,Calfa2est_post,'.');
xlabel('C_{\alpha 1}');
ylabel('C_{\alpha 2}');
title('Posterior conjunta: Calfa1 e Calfa2');
grid on;

figure
subplot(3,1,1)
histogram(Izest_post,50);
xlabel('I_z (kg m^2)');
ylabel('Frequencia');
grid on;

subplot(3,1,2)
histogram(Calfa1est_post,50);
xlabel('C_{\alpha 1}');
ylabel('Frequencia');
grid on;

subplot(3,1,3)
histogram(Calfa2est_post,50);
xlabel('C_{\alpha 2}');
ylabel('Frequencia');
grid on;


%% =========================================================
% 15. COMPARACAO COM OS DADOS EXPERIMENTAIS
% ==========================================================

% Simulacao usando a media posterior dos parametros
Xmedia = RK4(u,p_media,par,h,x0,model.nx);
ymedia = h_lat(Xmedia,u,p_media,par);

% Residuos
res_ay = ayf(idx_fit)-ymedia(1,idx_fit);
res_wz = wzf(idx_fit)-ymedia(2,idx_fit);

% RMSE
RMSE_ay = sqrt(mean(res_ay.^2));
RMSE_wz = sqrt(mean(res_wz.^2));

fprintf('\n========================================\n');
fprintf('ERRO DE RECONSTRUCAO\n');
fprintf('========================================\n');
fprintf('RMSE ay: %.6f m/s^2\n',RMSE_ay);
fprintf('RMSE wz: %.6f rad/s\n',RMSE_wz);

figure
subplot(2,1,1)
plot(t_fit,ayf(idx_fit),'b');
hold on;
plot(t_fit,ymedia(1,idx_fit),'r','LineWidth',1.5);
xlabel('Time (s)');
ylabel('a_y (m/s^2)');
legend('Experimental','Modelo - media posterior');
title('Aceleracao lateral');
grid on;

subplot(2,1,2)
plot(t_fit,wzf(idx_fit),'b');
hold on;
plot(t_fit,ymedia(2,idx_fit),'r','LineWidth',1.5);
xlabel('Time (s)');
ylabel('\omega_z (rad/s)');
legend('Experimental','Modelo - media posterior');
title('Velocidade de guinada');
grid on;


%% =========================================================
% 16. GRAFICOS DOS RESIDUOS
% ==========================================================

figure
subplot(2,1,1)
plot(t_fit,res_ay);
xlabel('Time (s)');
ylabel('Residuo a_y (m/s^2)');
grid on;
subplot(2,1,2)
plot(t_fit,res_wz);
xlabel('Time (s)');
ylabel('Residuo \omega_z (rad/s)');
grid on;

% SALVAR CHECKPOINT PARA CONTINUAR O MCMC
checkpoint_name = sprintf('Checkpoint_MCMC_experimental_GaussGauss_Nr20_hcorr_fromT_Zigzag2.mat');
save(checkpoint_name);
fprintf('Arquivo: %s\n',checkpoint_name);
fprintf('\nCheckpoint salvo. Ultima iteracao: %d\n', nstate);

%% =========================================================
% 17. FUNCOES LOCAIS DO MODELO QCAR
% ==========================================================

function x = RK4(u,p,par,h,x0,nx)
    N = length(u);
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

function dx = f_lat(x,dir,p,par)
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
    alfaf = betaf-dir;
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
    
