clear all ;clc;
%% 数值部分
% Beam (bending vibration)
E = 70e9; rho = 2700;
A = 1e-4; I = 1e-8; L = 1;

ne = 8; le = L/ne;

Ke = E*I/le^3 * ...
    [12  6*le -12  6*le;
     6*le 4*le^2 -6*le 2*le^2;
    -12 -6*le 12 -6*le;
     6*le 2*le^2 -6*le 4*le^2];

Me = rho*A*le/420 * ...
    [156 22*le 54 -13*le;
     22*le 4*le^2 13*le -3*le^2;
     54 13*le 156 -22*le;
    -13*le -3*le^2 -22*le 4*le^2];

ndof = 2*(ne+1);
K = zeros(ndof); M = zeros(ndof);

for e = 1:ne
    idx = [2*e-1 2*e 2*e+1 2*e+2];
    K(idx,idx) = K(idx,idx) + Ke;
    M(idx,idx) = M(idx,idx) + Me;
end

% Clamped-free beam
free = 3:ndof;
K = K(free,free);
M = M(free,free);

nd = size(M,1);

u0 = zeros(nd,1);
v0 = zeros(nd,1);

% 自由端竖向位移 DOF
v0(end-1) = 1.0;

F = @(t) zeros(nd,1);

beta  = 1/4;
gamma = 1/2;

dt = 1e-4;
T  = 0.2;

[u_hist, v_hist, a_hist, time] = newmark_solver(M, K, F, dt, T, u0, v0, beta, gamma);

w_num = u_hist(end-1, :);   % 自由端竖向位移

%% 解析解（前5阶模态）
[Phi, D] = eig(K, M);
omega = sqrt(diag(D));
[omega, id] = sort(omega);
Phi = Phi(:,id);

nmodes = 5;
omega5 = omega(1:nmodes);
Phi5 = Phi(:,1:nmodes);

modal_mass = diag(Phi5' * M * Phi5);
Phi5 = Phi5 ./ sqrt(modal_mass.');

q0 = Phi5' * M * u0;
qdot0 = Phi5' * M * v0;

q_ana = zeros(nmodes, numel(time));
for i = 1:nmodes
    q_ana(i, :) = q0(i) * cos(omega5(i) * time) + (qdot0(i) / omega5(i)) * sin(omega5(i) * time);
end

u_ana = Phi5 * q_ana;
w_ana = u_ana(end-1, :);

figure;
plot(time, w_num, 'r-', 'LineWidth', 1.5); hold on;
plot(time, w_ana, 'k--', 'LineWidth', 1.5);
grid on;

xlabel('Time (s)');
ylabel('自由端位移 w(L,t)');
legend('Newmark数值解', '解析解 (前5阶模态)');
title('悬臂梁自由振动');

exportgraphics(gcf, 'beam_free_vibration_5modes.png', 'Resolution', 300);

