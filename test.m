clear; clc; close all;

%% 1) 悬臂梁参数与有限元离散
L = 1.0;
E = 2.1e11;
rho = 7800;
b = 0.02;
h = 0.01;
A = b * h;
I = b * h^3 / 12;
n_elements = 20;

[K_full, M_full] = assemble_beam(L, E, I, rho, A, n_elements);
n_nodes = n_elements + 1;
n_dof = 2 * n_nodes;

fixed_dofs = [1, 2];
free_dofs = setdiff(1:n_dof, fixed_dofs, 'stable');
K_ff = K_full(free_dofs, free_dofs);
M_ff = M_full(free_dofs, free_dofs);

% 自由端节点的竖向自由度（已消元后的编号）
tip_node = n_nodes;
tip_uy_full = 2 * tip_node - 1;
[~, tip_uy_dof] = ismember(tip_uy_full, free_dofs);
tip_rz_full = 2 * tip_node;
[~, tip_rz_dof] = ismember(tip_rz_full, free_dofs);
tip_dofs = [tip_uy_dof; tip_rz_dof];

%% 2) 阻尼与外载
alpha = 0.05;
beta_r = 1e-4;
C_ff = alpha * M_ff + beta_r * K_ff;

lam = eigs(K_ff, M_ff, 3, 'sm');
omega = sort(sqrt(real(lam)));
f1 = omega(1) / (2 * pi);

F0 = 150;
fexc = 0.9 * f1;
F_full = @(t) harmonic_tip_force(t, size(M_ff,1), tip_uy_dof, F0, fexc);

%% 3) CB 降阶：把自由端两自由度作为边界自由度
k_keep = 6;
[M_red, K_red, T] = CB_reduce(M_ff, K_ff, tip_dofs, k_keep);
C_red = T' * C_ff * T;
F_red = @(t) T' * F_full(t);

%% 4) Newmark 时间积分
dt = 1e-4;
T_total = 1.0;
beta_nm = 1/4;
gamma_nm = 1/2;
u0 = zeros(size(M_ff,1), 1);
v0 = zeros(size(M_ff,1), 1);
u0_red = zeros(size(M_red,1), 1);
v0_red = zeros(size(M_red,1), 1);

[u_full, v_full, a_full, time_full] = newmark_linear_damped(M_ff, C_ff, K_ff, F_full, dt, T_total, u0, v0, beta_nm, gamma_nm);
[q_red, qd_red, qa_red, time_red] = newmark_linear_damped(M_red, C_red, K_red, F_red, dt, T_total, u0_red, v0_red, beta_nm, gamma_nm);

u_tip_full = u_full(tip_uy_dof, :);
u_tip_red = T(tip_uy_dof, :) * q_red;

rel_tip_err = norm(u_tip_red - u_tip_full) / max(norm(u_tip_full), 1e-16);
tip_peak_full = max(abs(u_tip_full));
tip_peak_red = max(abs(u_tip_red));

%% 5) 输出
nd_full = size(M_ff, 1);
nd_red = size(M_red, 1);

fprintf('悬臂梁自由端简谐外力 CB 降阶算例\n');
fprintf('全阶自由度 = %d\n', nd_full);
fprintf('降阶自由度 = %d\n', nd_red);
fprintf('降阶比例 = %.4f\n', nd_red / nd_full);
fprintf('第一阶频率 f1 = %.3f Hz\n', f1);
fprintf('激励频率 fexc = %.3f Hz\n', fexc);
fprintf('自由端位移峰值：全阶 = %.6e m, CB = %.6e m\n', tip_peak_full, tip_peak_red);
fprintf('自由端位移相对误差 = %.6e\n', rel_tip_err);

%% 6) 绘图
figure('Color', 'w', 'Position', [100, 100, 900, 520]);
plot(time_full, u_tip_full, 'b-', 'LineWidth', 1.4); hold on;
plot(time_red, u_tip_red, 'r--', 'LineWidth', 1.4);
grid on;
xlabel('时间 (s)');
ylabel('自由端竖向位移 (m)');
title('悬臂梁自由端简谐外力响应：全阶 vs CB');
legend('全阶', 'CB 降阶', 'Location', 'best');

%% 辅助函数：简谐外力
function f = harmonic_tip_force(t, nd, tip_uy_dof, F0, fexc)
    f = zeros(nd, 1);
    f(tip_uy_dof) = F0 * sin(2 * pi * fexc * t);
end


%% 辅助函数：阻尼 Newmark 求解
function [u_hist, v_hist, a_hist, time] = newmark_linear_damped(M, C, K, F, dt, T_total, u0, v0, beta, gamma)
    nd = length(u0);
    nt = floor(T_total / dt);
    time = linspace(0, nt * dt, nt + 1);

    u_hist = zeros(nd, nt + 1);
    v_hist = zeros(nd, nt + 1);
    a_hist = zeros(nd, nt + 1);

    u = u0;
    v = v0;
    f0 = F(0);
    a = M \ (f0 - C * v - K * u);

    u_hist(:, 1) = u;
    v_hist(:, 1) = v;
    a_hist(:, 1) = a;

    a0 = 1 / (beta * dt^2);
    a1 = gamma / (beta * dt);
    a2 = 1 / (beta * dt);
    a3 = 1 / (2 * beta) - 1;
    a4 = gamma / beta - 1;
    a5 = dt * (gamma / (2 * beta) - 1);
    a6 = dt * (1 - gamma);
    a7 = gamma * dt;

    K_eff = K + a1 * C + a0 * M;

    for n = 1:nt
        f = F(time(n+1));
        f_eff = f + M * (a0 * u + a2 * v + a3 * a) + C * (a1 * u + a4 * v + a5 * a);

        u_new = K_eff \ f_eff;
        a_new = a0 * (u_new - u) - a2 * v - a3 * a;
        v_new = v + a6 * a + a7 * a_new;

        u = u_new;
        v = v_new;
        a = a_new;

        u_hist(:, n+1) = u;
        v_hist(:, n+1) = v;
        a_hist(:, n+1) = a;
    end
end


%% 辅助函数：梁单元组装
function [K, M] = assemble_beam(L, E, I, rho, A, n_elements)
    n_nodes = n_elements + 1;
    n_dofs = 2 * n_nodes;
    K = zeros(n_dofs);
    M = zeros(n_dofs);
    le = L / n_elements;

    for e = 1:n_elements
        Ke = E * I / le^3 * [12, 6*le, -12, 6*le; ...
                             6*le, 4*le^2, -6*le, 2*le^2; ...
                             -12, -6*le, 12, -6*le; ...
                             6*le, 2*le^2, -6*le, 4*le^2];
        Me = rho * A * le / 420 * [ ...
            156,    22*le,   54,   -13*le; ...
            22*le,   4*le^2,  13*le, -3*le^2; ...
            54,      13*le,   156,  -22*le; ...
           -13*le,  -3*le^2, -22*le,  4*le^2];
        nodes = [e, e+1];
        dofs = [2*nodes(1)-1, 2*nodes(1), 2*nodes(2)-1, 2*nodes(2)];
        K(dofs, dofs) = K(dofs, dofs) + Ke;
        M(dofs, dofs) = M(dofs, dofs) + Me;
    end
end
