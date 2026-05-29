clear all;  clc;

%% 数值部分
% Bar (axial vibration)
E = 70e9; rho = 2700; A = 1e-4; L = 1;
ne = 10; %元素个数
le = L/ne;  %元素长

Ke = E*A/le * [1 -1; -1 1];
Me = rho*A*le/6 * [2 1; 1 2];

nn = ne+1;
K = zeros(nn); M = zeros(nn);

for e = 1:ne
    idx = [e e+1];
    K(idx,idx) = K(idx,idx) + Ke;
    M(idx,idx) = M(idx,idx) + Me;
end

% 悬臂梁约束：删除第一行——一端固定，一端自由
K = K(2:end,2:end);
M = M(2:end,2:end);
nd = size(M,1);

% Initial conditions
% 速度激励
u0 = zeros(nd,1);
v0 = zeros(nd,1);
v0(end) = 1.0;
F = @(t) zeros(nd, 1);

% % 脉冲激励
% u0 = zeros(nd, 1);
% v0 = zeros(nd, 1);
% % 脉冲力作用在自由端
% impulse_magnitude = 1.0;
% impulse_duration = 1e-3;
% F = @(t) (t < impulse_duration) * [zeros(nd-1,1); impulse_magnitude];

% Newmark parameters
beta = 1/4;
gamma = 1/2;

% Time settings
dt = 1e-6;
T  = 0.001;
% Solve
[u,v,a,time] = newmark_solver(M, K, F, dt, T, u0, v0, beta, gamma);

%% 解析解 
[V, D] = eig(K, M);
omega= sqrt(diag(D));
f_num = omega/(2*pi);
[omega, id] = sort(omega);
V = V(:,id);
% %phi1 = V(:,1);
% phi1 = V(:,id(1));
% omega1 = omega(1);


fprintf('\n数值模态分析结果:\n');
for i = 1:min(3, length(f_num))
    fprintf('第%d阶频率: %.2f Hz\n', i, f_num(i));
end

for n = 1:3
    f_theory = (2*n-1)/(4*L) * sqrt(E/rho);
    fprintf('第%d阶理论频率: %.2f Hz\n', n, f_theory);
end

% q1d0 = phi1' * M * v0;   
% m1 = phi1' * M * phi1;
% q1d0 = q1d0 / m1;  % 质量归一化
% q1_ana = (q1d0/omega1) * sin(omega1*time);

Nm = size(V,2);           % 模态总数 = nd
u_ana = zeros(nd, length(time));

for m = 1:Nm
    phi_m   = V(:,m);
    omega_m = omega(m);

    qmd0 = phi_m' * M * v0;
    mm   = phi_m' * M * phi_m;
    qmd0 = qmd0 / mm;
    qm = (qmd0 / omega_m) * sin(omega_m * time);

    u_ana = u_ana + phi_m * qm;
end

u_ana_tip = u_ana(end,:);

figure;
plot(time, u(end,:), 'b', 'LineWidth', 1.5); 
hold on;
plot(time, u_ana_tip, 'r--', 'LineWidth', 1.5);
legend('Newmark数值解', '解析解(全模态)');
xlabel('时间 (s)'); 
ylabel('自由端位移 (m)');
title('固定-自由杆轴向振动：自由端响应');
grid on;
