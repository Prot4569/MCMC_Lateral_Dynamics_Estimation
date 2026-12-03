clc
clear
close all

% LOAD EXPERIMENTAL DATA
load dados_QCAR_zigzag14.mat

figure
subplot(2,1,1)
plot(t,dir,'b');
xlabel('Time (s)');
ylabel('\delta (rad)');
%title('Experimental steering angle');
grid on;

subplot(2,1,2)
plot(t,vx,'b');
xlabel('Time (s)');
ylabel('v_x (m/s)');
%title('Experimental longitudinal velocity');
grid on;

figure
subplot(2,1,1)
plot(t,ayf,'b');
xlabel('Time (s)');
ylabel('a_y (m/s^2)');
%title('Experimental lateral acceleration');
grid on;

subplot(2,1,2)
plot(t,wzf,'b');
xlabel('Time (s)');
ylabel('\omega_z (rad/s)');
%title('Experimental yaw rate');
grid on;


% NOMINAL SYSTEM PARAMETERS
par.m = 2.8;
par.L = 0.256;
par.a2 = 0.134;
par.a1 = par.L-par.a2;

par.Iz = par.m*(.2^2+.3^2)/12;
par.Calfa1 = 7.75;
par.Calfa2 = 7.75;

p = [par.Iz;par.Calfa1;par.Calfa2];
n_parameters = length(p);

% SIMULATION PARAMETERS
h = t(2)-t(1); % integration time step (equal to the experimental sampling interval) = 0.01
t_start = 0;
t_max = t(end); % maximum experiment duration
experiment_times = 0.5:0.1:t_max; % vector of total experiment durations
n_experiment_times = length(experiment_times);
det_FIM_ay = zeros(n_experiment_times,1);
det_FIM_wz = zeros(n_experiment_times,1);

% SYSTEM INITIAL CONDITIONS
data.nx = 3; % vy, wz, and phi - internal states of the model
x0 = zeros(data.nx,1); 

% PARAMETER PERTURBATIONS
relative_perturbation = 0.01; % 1% perturbation for each parameter

% VARIABLES FOR STORING THE JACOBIAN AT THE OPTIMAL TIME
J_ay_optimal = [];
J_wz_optimal = [];
t_optimal_ay = [];
t_optimal_wz = [];
T_optimal_ay = [];
T_optimal_wz = [];

% LONGITUDINAL VELOCITY
par.vx = mean(vx); % approximation used to linearize the system

for i = 1:n_experiment_times
    tf = experiment_times(i);
    t = t_start:h:tf;
    N = length(t);

    % MEASURED DATA
    u = dir(1:N);

    % SENSITIVITY COEFFICIENT (JACOBIAN)
    % Columns: Iz, Calpha1, Calpha2
    % Rows: time samples
    J_ay = zeros(N,n_parameters);
    J_wz = zeros(N,n_parameters);

    % PERTURB EACH PARAMETER INDIVIDUALLY
    for j = 1:n_parameters
        d = zeros(n_parameters,1);
        d(j) = relative_perturbation*p(j);

        p_plus = p+d;
        p_minus = p-d;

        % PARAMETERS +1%
        x_plus = RK4(u,p_plus,par,h,x0,data.nx);

        % PARAMETERS -1%
        x_minus = RK4(u,p_minus,par,h,x0,data.nx);

        % MODEL OUTPUTS [ay; wz]
        y_plus = h_lat(x_plus,u,p_plus,par);
        y_minus = h_lat(x_minus,u,p_minus,par);

        % FINITE DIFFERENCES
        J_ay(:,j) = (y_plus(1,:)-y_minus(1,:))'/(2*d(j));
        J_wz(:,j) = (y_plus(2,:)-y_minus(2,:))'/(2*d(j));
    end

    % INFORMATION MATRIX FOR EACH MEASUREMENT
    F_ay = J_ay'*J_ay;
    F_wz = J_wz'*J_wz;

    % DETERMINANT OF THE INFORMATION MATRIX FOR EACH MEASUREMENT
    det_FIM_ay(i) = det(F_ay);
    det_FIM_wz(i) = det(F_wz);

    % CHECK RELATIVE INFORMATION GAIN
    if i > 1
        increase_ay = det_FIM_ay(i)/det_FIM_ay(i-1) - 1;
        increase_wz = det_FIM_wz(i)/det_FIM_wz(i-1) - 1;

        % 1% CRITERION
        if increase_ay < 0.01 && isempty(J_ay_optimal)
            J_ay_optimal = J_ay;
            t_optimal_ay = t;
            T_optimal_ay = tf;
        end

        if increase_wz < 0.01 && isempty(J_wz_optimal)
            J_wz_optimal = J_wz;
            t_optimal_wz = t;
            T_optimal_wz = tf;
        end
    end
end

% ANALYSIS 1 - OPTIMAL DESIGN BASED ON THE 1% CRITERION
figure
semilogy(experiment_times,abs(det_FIM_ay),'LineWidth',2)
grid on
xlabel('Total experiment duration (s)')
ylabel('|det(J_{a_y}^T J_{a_y})|')
%title('Optimal Design - Sensitivity of a_y - Log Scale')

figure
semilogy(experiment_times,abs(det_FIM_wz),'LineWidth',2)
grid on
xlabel('Total experiment duration (s)')
ylabel('|det(J_{\omega_z}^T J_{\omega_z})|')
%title('Optimal Design - Sensitivity of \omega_z - Log Scale')

if isempty(J_ay_optimal)
    fprintf('\n')
    fprintf('====================================================\n')
    fprintf(' 1%% CRITERION FOR a_y NOT REACHED\n')
    fprintf('====================================================\n')
    fprintf('No experiment duration resulted in an increase below 1%%.\n')
else
    idx_optimal_ay = find(experiment_times == T_optimal_ay);

    optimal_increase_ay = det_FIM_ay(idx_optimal_ay)/det_FIM_ay(idx_optimal_ay-1) - 1;

    fprintf('\n')
    fprintf('====================================================\n')
    fprintf(' OPTIMAL EXPERIMENT DURATION FOR a_y USING THE 1%% CRITERION\n')
    fprintf('====================================================\n')
    fprintf('Time = %.4f s\n',T_optimal_ay)
    fprintf('det(J_{a_y}^T J_{a_y}) = %.6e\n',det_FIM_ay(idx_optimal_ay))
    fprintf('Increase relative to the previous duration = %.2f%%\n', ...
        100*optimal_increase_ay)
end

if isempty(J_wz_optimal)
    fprintf('\n')
    fprintf('====================================================\n')
    fprintf(' 1%% CRITERION FOR w_z NOT REACHED\n')
    fprintf('====================================================\n')
    fprintf('No experiment duration resulted in an increase below 1%%.\n')
else
    idx_optimal_wz = find(experiment_times == T_optimal_wz);

    optimal_increase_wz = det_FIM_wz(idx_optimal_wz)/det_FIM_wz(idx_optimal_wz-1) - 1;

    fprintf('\n')
    fprintf('====================================================\n')
    fprintf(' OPTIMAL EXPERIMENT DURATION FOR w_z USING THE 1%% CRITERION\n')
    fprintf('====================================================\n')
    fprintf('Time = %.4f s\n',T_optimal_wz)
    fprintf('det(J_{w_z}^T J_{w_z}) = %.6e\n',det_FIM_wz(idx_optimal_wz))
    fprintf('Increase relative to the previous duration = %.2f%%\n', ...
        100*optimal_increase_wz)
end

% ANALYSIS 2 - CALCULATION OF SCALED SENSITIVITY COEFFICIENTS
if ~isempty(J_ay_optimal)

    S_reduced_ay = J_ay_optimal.*p';

    figure
    plot(t_optimal_ay,S_reduced_ay,'LineWidth',1.5)
    grid on
    xlabel('Time (s)')
    ylabel('Scaled sensitivity - a_y')
    legend('I_z','C_{\alpha1}','C_{\alpha2}','Location','best')
    %title('Scaled sensitivity - a_y')
end

if ~isempty(J_wz_optimal)

    S_reduced_wz = J_wz_optimal.*p';

    figure
    plot(t_optimal_wz,S_reduced_wz,'LineWidth',1.5)
    grid on
    xlabel('Time (s)')
    ylabel('Scaled sensitivity - w_z')
    legend('I_z','C_{\alpha1}','C_{\alpha2}','Location','best')
    %title('Scaled sensitivity - w_z')
end

% RK4 INTEGRATION FUNCTION
function x = RK4(u,p,par,h,x0,nx)

N = length(u);

x = zeros(nx,N);
x(:,1) = x0;

for k = 1:N-1

    xk = x(:,k);

    k1 = f_lat(xk,u(k),p,par);
    k2 = f_lat(xk+k1*h/2,u(k),p,par);
    k3 = f_lat(xk+k2*h/2,u(k),p,par);
    k4 = f_lat(xk+k3*h,u(k),p,par);

    x(:,k+1) = xk+h*(k1+2*k2+2*k3+k4)/6;
end
end

% LATERAL DYNAMICS FUNCTION
function dx = f_lat(x,delta,p,par)

    vy = x(1);
    wz = x(2);

    vx = par.vx;
    m = par.m;
    a1 = par.a1;
    a2 = par.a2;

    Iz = p(1);
    Calfa1 = p(2);
    Calfa2 = p(3);

    betaf = (vy+a1*wz)/vx;
    betar = (vy-a2*wz)/vx;

    alfaf = betaf-delta;
    alfar = betar;

    Fy1 = -Calfa1*alfaf;
    Fy2 = -Calfa2*alfar;

    dx = zeros(length(x),1);

    dx(1) = (Fy1+Fy2-m*wz*vx)/m;
    dx(2) = (a1*Fy1-a2*Fy2)/Iz;
    dx(3) = wz;
end

% OUTPUT FUNCTION
function y = h_lat(x,u,p,par)

    vy = x(1,:);
    wz = x(2,:);

    vx = par.vx;
    m = par.m;
    a1 = par.a1;
    a2 = par.a2;

    Calfa1 = p(2);
    Calfa2 = p(3);

    betaf = (vy+a1*wz)/vx;
    betar = (vy-a2*wz)/vx;

    alfaf = betaf-u;
    alfar = betar;

    Fy1 = -Calfa1*alfaf;
    Fy2 = -Calfa2*alfar;

    ay = (Fy1+Fy2)/m;

    y = [ay;wz];
end