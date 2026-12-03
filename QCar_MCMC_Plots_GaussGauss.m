clc
close all
clear all

load('Checkpoint_MCMC_experimental_GaussGauss_Nr21_hcorr_fromT_Zigzag17.mat')

%% =========================================================
% SELECT THE TIME WINDOW STORED IN THE CHECKPOINT
% ==========================================================
% Use the estimation-window variables saved in the checkpoint whenever
% available. If t_fit_staqrt is absent, use the final 9 seconds of the record.
if ~exist('t_fit_start','var') || isempty(t_fit_start)
    t_fit_start = 0;
end
if ~exist('t_fit_end','var') || isempty(t_fit_end) || isinf(t_fit_end)
    t_fit_end = t(end);
end

idx_fit = (t >= t_fit_start) & (t <= t_fit_end);
if ~any(idx_fit)
    error('The selected estimation window contains no samples. Check t_fit_start and t_fit_end.');
end

t_fit = t(idx_fit);
N_fit = numel(t_fit);
fprintf('Estimation window used for comparison: %.3f s to %.3f s (%d samples)\n', ...
    t_fit(1), t_fit(end), N_fit);

%% =========================================================
% EXPERIMENTAL MEASUREMENTS AND INPUTS
% ==========================================================
% These plots show the complete experimental record.
% The dashed vertical lines indicate the time window used for estimation.

figure
subplot(2,1,1)
plot(t,ayf,'b','LineWidth',1.2);
hold on;
xline(t_fit_start,'r--','Estimation start');
if isfinite(t_fit_end) && t_fit_end < t(end)
    xline(t_fit_end,'r--','Estimation end');
end
xlabel('Time (s)');
ylabel('a_y (m/s^2)');
%title('Measured lateral acceleration');
grid on;

subplot(2,1,2)
plot(t,wzf,'b','LineWidth',1.2);
hold on;
xline(t_fit_start,'r--','Estimation start');
if isfinite(t_fit_end) && t_fit_end < t(end)
    xline(t_fit_end,'r--','Estimation end');
end
xlabel('Time (s)');
ylabel('\omega_z (rad/s)');
%title('Measured yaw rate');
grid on;

figure
subplot(2,1,1)
plot(t,u,'b','LineWidth',1.2);
hold on;
xline(t_fit_start,'r--','Estimation start');
if isfinite(t_fit_end) && t_fit_end < t(end)
    xline(t_fit_end,'r--','Estimation end');
end
xlabel('Time (s)');
ylabel('\delta (rad)');
%title('Steering angle input');
grid on;

subplot(2,1,2)
plot(t,vx,'b','LineWidth',1.2);
hold on;
xline(t_fit_start,'r--','Estimation start');
if isfinite(t_fit_end) && t_fit_end < t(end)
    xline(t_fit_end,'r--','Estimation end');
end
xlabel('Time (s)');
ylabel('v_x (m/s)');
%title('Measured longitudinal velocity');
grid on;


figure
subplot(3,1,1)
plot(Izest,'LineWidth',1.2);
xline(nburn,'y--');
xlabel('Chain states');
ylabel('I_z (kg m^2)');
ylim([0.03 0.05])
grid on;

subplot(3,1,2)
plot(Calfa1est,'LineWidth',1.2);
xline(nburn,'y--');
xlabel('Chain states');
ylabel('C_{\alpha 1}');
ylim([4.5 8.5])
grid on;

subplot(3,1,3)
plot(Calfa2est,'LineWidth',1.2);
xline(nburn,'y--');
xlabel('Chain states');
ylabel('C_{\alpha 2}');
ylim([2.5 8])
grid on;

%% =========================================================
% 11. POSTERIOR, LIKELIHOOD, CUMULATIVE ACCEPTED STATES, AND ACCEPTANCE RATE
% ==========================================================

figure
plot(posterior);
xlabel('Chain states');
ylabel('Negative log-posterior');
grid on;

figure
plot(likelihood);
xlabel('Chain states');
ylabel('Negative log-likelihood');
grid on;

figure
plot(conta);
xlabel('Chain states');
ylabel('Cumulative accepted states');
grid on;
taxa_aceitacao = 100*(cont-1)/(nstate-1);
fprintf('\nAcceptance rate: %.2f %%\n',taxa_aceitacao);

%% =========================================================
% 12. BURN-IN DISCARD
% ==========================================================

idx = (nburn+1):nstate;
Izest_post = Izest(idx);
Calfa1est_post = Calfa1est(idx);
Calfa2est_post = Calfa2est(idx);
p_post = [Izest_post;Calfa1est_post;Calfa2est_post];

%% =========================================================
% 13. POSTERIOR STATISTICS
% ==========================================================

p_media = mean(p_post,2);
p_std = std(p_post,0,2);
p_IC95 = zeros(3,2);
for j = 1:3
    p_IC95(j,:) = prctile(p_post(j,:),[2.5 97.5]);
end
nomes = {'Iz';'Calfa1';'Calfa2'};
fprintf('\n========================================\n');
fprintf('MCMC RESULTS - QCAR EXPERIMENTAL DATA\n');
fprintf('========================================\n');

for j = 1:3
    fprintf('\nParameter: %s\n',nomes{j});
    fprintf('Posterior mean: %.10f\n',p_media(j));
    fprintf('Posterior standard deviation: %.10f\n',p_std(j));
    fprintf('95%% CI: [%.10f, %.10f]\n',p_IC95(j,1),p_IC95(j,2));
end


%% =========================================================
% 14. CORRELATION ANALYSIS OF POSTERIOR DISTRIBUTIONS
% ==========================================================

figure
plot(Izest_post,Calfa1est_post,'.','LineWidth',1.2);
xlabel('I_z (kg m^2)');
ylabel('C_{\alpha 1}');
%title('Joint posterior: Iz and Calpha1');
grid on;

figure
plot(Izest_post,Calfa2est_post,'.','LineWidth',1.2);
xlabel('I_z (kg m^2)');
ylabel('C_{\alpha 2}');
%title('Joint posterior: Iz and Calpha2');
grid on;

figure
plot(Calfa1est_post,Calfa2est_post,'.','LineWidth',1.2);
xlabel('C_{\alpha 1}');
ylabel('C_{\alpha 2}');
%title('Joint posterior: Calpha1 and Calpha2');
grid on;

figure
subplot(3,1,1)
histogram(Izest_post,'BinMethod', 'auto');
xlabel('I_z (kg m^2)');
ylabel('Frequency');
grid on;

subplot(3,1,2)
histogram(Calfa1est_post,'BinMethod', 'auto');
xlabel('C_{\alpha 1}');
ylabel('Frequency');
grid on;

subplot(3,1,3)
histogram(Calfa2est_post,'BinMethod', 'auto');
xlabel('C_{\alpha 2}');
ylabel('Frequency');
grid on;


%% =========================================================
% 15. COMPARISON WITH EXPERIMENTAL DATA
% ==========================================================

% Simulate the complete experiment from its original initial condition.
% The state trajectory must not be restarted at t_fit_start.
X_mean = RK4(u,p_media,par,h,x0,model.nx);
y_mean_full = measurement_model(X_mean,u,p_media,par);
y_mean = y_mean_full(:,idx_fit);

% Crop measured and simulated outputs to the selected estimation window.
ay_meas_fit = ayf(idx_fit);
wz_meas_fit = wzf(idx_fit);
ay_model_fit = y_mean(1,:);
wz_model_fit = y_mean(2,:);

% Residuals and performance metrics within the selected time window.
res_ay = ay_meas_fit-ay_model_fit;
res_wz = wz_meas_fit-wz_model_fit;

RMSE_ay = sqrt(mean(res_ay.^2));
RMSE_wz = sqrt(mean(res_wz.^2));

R2_ay = 1 - sum(res_ay.^2)/sum((ay_meas_fit-mean(ay_meas_fit)).^2);
R2_wz = 1 - sum(res_wz.^2)/sum((wz_meas_fit-mean(wz_meas_fit)).^2);

fprintf('\n========================================\n');
fprintf('RECONSTRUCTION ERROR\n');
fprintf('========================================\n');
fprintf('RMSE ay: %.6f m/s^2\n',RMSE_ay);
fprintf('RMSE wz: %.6f rad/s\n',RMSE_wz);
fprintf('R2 ay: %.6f\n',R2_ay);
fprintf('R2 wz: %.6f\n',R2_wz);

figure
subplot(2,1,1)
plot(t_fit,ay_meas_fit,'b');
hold on;
plot(t_fit,ay_model_fit,'r','LineWidth',1.5);
xlabel('Time (s)');
ylabel('a_y (m/s^2)');
legend('Experimental','Model - posterior mean');
%title('Lateral acceleration');
grid on;

subplot(2,1,2)
plot(t_fit,wz_meas_fit,'b');
hold on;
plot(t_fit,wz_model_fit,'r','LineWidth',1.5);
xlabel('Time (s)');
ylabel('\omega_z (rad/s)');
legend('Experimental','Model - posterior mean');
%title('Yaw rate');
grid on;


%% =========================================================
% 16. RESIDUAL PLOTS
% ==========================================================

figure
subplot(2,1,1)
plot(t_fit,res_ay);
xlabel('Time (s)');
ylabel('Lateral-acceleration residual (m/s^2)');
grid on;

subplot(2,1,2)
plot(t_fit,res_wz);
xlabel('Time (s)');
ylabel('Yaw-rate residual (rad/s)');
grid on;

fprintf('\n========================================\n');
fprintf('ADDITIONAL INFORMATION\n');
fprintf('========================================\n');

fprintf('Random-walk step size: %.6f \n',wIz/p0(1));
fprintf('Number of states: %.0f \n',nstate);
fprintf('Burn-in length: %.0f \n',nburn);
%% =========================================================
% 17. LOCAL QCAR MODEL FUNCTIONS
% ==========================================================

function x = RK4(u,p,par,h,x0,nx)
    N = length(u);
    x = zeros(nx,N);
    x(:,1) = x0;
    for k = 1:N-1
        uk = u(k);
        k1 = lateral_dynamics(x(:,k),uk,p,par);
        k2 = lateral_dynamics(x(:,k)+h*k1/2,uk,p,par);
        k3 = lateral_dynamics(x(:,k)+h*k2/2,uk,p,par);
        k4 = lateral_dynamics(x(:,k)+h*k3,uk,p,par);
        x(:,k+1) = x(:,k)+h/6*(k1+2*k2+2*k3+k4);
    end
end

function dx = lateral_dynamics(x,dir,p,par)
    vy = x(1);
    wz = x(2);
    Iz = p(1);
    Calfa1 = p(2);
    Calfa2 = p(3);
    m = par.m;
    a1 = par.a1;
    a2 = par.a2;
    vx = par.vx;

    beta_f = (vy+a1*wz)/vx;
    beta_r = (vy-a2*wz)/vx;
    alpha_f = beta_f-dir;
    alpha_r = beta_r;

    Fy_front = -Calfa1*alpha_f;
    Fy_rear = -Calfa2*alpha_r;

    vy_dot = (Fy_front+Fy_rear-m*wz*vx)/m;
    wz_dot = (a1*Fy_front-a2*Fy_rear)/Iz;
    psi_dot = wz;

    dx = [vy_dot;wz_dot;psi_dot];
end


function y_model = measurement_model(x,u,p,par)
    vy = x(1,:);
    wz = x(2,:);
    Calfa1 = p(2);
    Calfa2 = p(3);
    m = par.m;
    a1 = par.a1;
    a2 = par.a2;
    vx = par.vx;

    beta_f = (vy+a1*wz)/vx;
    beta_r = (vy-a2*wz)/vx;
    alpha_f = beta_f-u;
    alpha_r = beta_r;

    Fy_front = -Calfa1.*alpha_f;
    Fy_rear = -Calfa2.*alpha_r;

    ay = (Fy_front+Fy_rear)/m;

    y_model = [ay;wz];
end