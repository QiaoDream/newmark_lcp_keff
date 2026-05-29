% 三维板/梁组合结构碰撞算例：全阶 vs CB 降阶对比
% 参数：F0 = 50, dt = 1e-4
% 数据来源：mass_stiffness.mat
% 说明：
% 1) 读取质量阵 M 和刚度阵 K
% 2) 单独消元固定边界自由度
% 3) 双侧刚性墙接触（节点 11、22 的 z 向）
% 4) 第一振型 z 向位移最大节点施加半正弦脉冲
% 5) CB 边界须含接触节点与激励节点（整节点 6 DOF）

clear; clc; close all;

%% 1) 读取矩阵
[M0, K0] = load_mass_stiffness_local();
fixed_dofs_full = identify_fixed_boundary_dofs(K0);
[M, K, dof_map, free_dofs] = remove_dofs(M0, K0, fixed_dofs_full);
nd = size(M, 1);

fprintf('读取完成：原始自由度 = %d，固定边界自由度 = %d，消元后自由度 = %d\n', ...
    size(M0, 1), numel(fixed_dofs_full), nd);

%% 2) Rayleigh 阻尼
zeta_target = [0.0001, 0.001];
[alpha, beta_r, omega_est] = estimate_rayleigh_damping(M, K, zeta_target);
C = alpha * M + beta_r * K;

fprintf('Rayleigh 阻尼：alpha = %.6e, beta = %.6e\n', alpha, beta_r);
fprintf('估计的前两阶圆频率：omega1 = %.3f rad/s, omega2 = %.3f rad/s\n', omega_est(1), omega_est(2));

%% 3) 半正弦脉冲
[force_dof, force_node, f1] = select_pulse_force_dof(M, K, free_dofs);
F0 = 50;
pulse_period = 0.01;
pulse_width = 0.005;
F = @(t) half_sine_pulse_train_force(t, nd, force_dof, F0, pulse_period, pulse_width);

fprintf('半正弦脉冲节点 = %d, 全局自由度 = %d, pulse_period = %.4f s, pulse_width = %.4f s\n', ...
    force_node, free_dofs(force_dof), pulse_period, pulse_width);
fprintf('第一频率 f1 = %.3f Hz\n', f1);

%% 4) 时间积分
u0 = zeros(nd, 1);
v0 = zeros(nd, 1);
dt = 1e-4;
T = 0.1;
beta_nm = 1/4;
gamma_nm = 1/2;

%% 5) 接触
contact_dofs_full = [63; 129];
contact_dofs = dof_map(contact_dofs_full);
if any(contact_dofs == 0)
    error('接触自由度中存在已被固定边界消元的自由度。');
end

wall_gap = 3e-4;
nc = 2 * numel(contact_dofs);
C_contact = sparse(nc, nd);
gap_vec = wall_gap * ones(nc, 1);
for i = 1:numel(contact_dofs)
    dof = contact_dofs(i);
    C_contact(2*i-1, dof) = -1;
    C_contact(2*i,   dof) =  1;
end

contact = struct();
contact.C = C_contact;
contact.B = C_contact';
contact.gap = gap_vec;
contact.z0 = [];
contact.continueOnFail = false;
contact.e = 0.6;
contact.theta = 1.0;
contact.gapTol = 1e-10;
contact.projectPosition = false;
contact.lcpRegScale = 1e-8;

%% 6) 全阶
fprintf('开始全阶模型计算...\n');
tic;
[u_full, v_full, ~, time_full, ~, ~, lcp_full] = ...
    newmark_solver_lcp_impulse_damped_keff(M, C, K, F, dt, T, u0, v0, beta_nm, gamma_nm, contact);
t_full = toc;

u_full_contact = u_full(contact_dofs, :);
u_full_force = u_full(force_dof, :);
E_full = compute_energy(M, K, u_full, v_full);
W_full = compute_external_work(F, time_full, u_full, force_dof);
energy_balance_full = E_full - E_full(1) - W_full;
full_energy_err = norm(energy_balance_full, 2) / max(norm(W_full, 2), 1e-16);
full_active_steps = nnz(lcp_full.active);

clear u_full v_full E_full W_full energy_balance_full 
%lcp_full

%% 7) CB（边界 = 接触节点 + 激励节点）
contact_nodes = [11; 22];
boundary_nodes = unique([contact_nodes(:); force_node], 'stable');
boundary_dofs_full = node_dofs_full(boundary_nodes);
boundary_dofs = dof_map(boundary_dofs_full);
if any(boundary_dofs == 0)
    error('CB 边界自由度中存在被消元的自由度。');
end
boundary_dofs = unique(boundary_dofs(:), 'stable');
k_keep = 200;

fprintf('CB 边界节点 = [%s]\n', num2str(boundary_nodes.'));
fprintf('CB 边界自由度数 = %d, 保留模态数 = %d\n', numel(boundary_dofs), k_keep);

fprintf('开始 CB 降阶模型计算...\n');
tic;
[u_cb, v_cb, ~, time_cb, ~, ~, lcp_cb, cb_info] = ...
    newmark_solver_lcp_impulse_damped_cb_keff( ...
    M, C, K, F, dt, T, u0, v0, beta_nm, gamma_nm, contact, boundary_dofs, k_keep);
t_cb = toc;

u_cb_contact = u_cb(contact_dofs, :);
u_cb_force = u_cb(force_dof, :);
E_cb = compute_energy(M, K, u_cb, v_cb);
W_cb = compute_external_work(F, time_cb, u_cb, force_dof);
energy_balance_cb = E_cb - E_cb(1) - W_cb;
cb_energy_err = norm(energy_balance_cb, 2) / max(norm(W_cb, 2), 1e-16);

%% 8) 指标
err_contact_1 = sqrt(sum((u_cb_contact(1,:) - u_full_contact(1,:)).^2) / max(sum(u_full_contact(1,:).^2), 1e-16));
err_contact_2 = sqrt(sum((u_cb_contact(2,:) - u_full_contact(2,:)).^2) / max(sum(u_full_contact(2,:).^2), 1e-16));
err_force = sqrt(sum((u_cb_force - u_full_force).^2) / max(sum(u_full_force.^2), 1e-16));

nd_red = size(cb_info.Mr, 1);
reduction_ratio = nd_red / nd;
speedup = t_full / max(t_cb, 1e-12);

fprintf('\n================ 结果汇总 ================\n');
fprintf('全阶自由度 nd_full = %d\n', nd);
fprintf('降阶自由度 nd_red  = %d\n', nd_red);
fprintf('降阶比例 nd_red/nd_full = %.4f\n', reduction_ratio);
fprintf('全阶耗时 t_full = %.4f s, 降阶 t_cb = %.4f s, 加速比 = %.2f\n', t_full, t_cb, speedup);
fprintf('接触 DOF1 相对误差 = %.6e\n', err_contact_1);
fprintf('接触 DOF2 相对误差 = %.6e\n', err_contact_2);
fprintf('激励 DOF 相对误差 = %.6e\n', err_force);
fprintf('全阶能量残差 = %.6e, 降阶 = %.6e\n', full_energy_err, cb_energy_err);
fprintf('全阶接触激活步数 = %d, 降阶 = %d\n', full_active_steps, nnz(lcp_cb.active));
fprintf('k_keep=%d 时若仍有差，可增大 k_keep；k=n_i 时线性段应与全阶一致（模态截断外）\n', k_keep);
fprintf('==========================================\n');

%% 9) 图
figure('Color', 'w', 'Units', 'pixels', 'Position', [60 60 1600 920], 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(time_full, u_full_contact(1,:), 'b-', 'LineWidth', 1.1); hold on;
plot(time_cb, u_cb_contact(1,:), 'r--', 'LineWidth', 1.1);
yline(+wall_gap, 'k--', 'LineWidth', 1.0);
yline(-wall_gap, 'k--', 'LineWidth', 1.0);
grid on;
set(gca, 'FontSize', 14, 'LooseInset', max(get(gca, 'TightInset'), 0.01));
xlabel('时间 (s)', 'FontSize', 14);
ylabel('u_{z,63} (m)', 'FontSize', 14);
legend('全阶', 'CB', '上墙', '下墙', 'Location', 'best', 'FontSize', 10);
title('节点 63 的 z 向位移', 'FontSize', 14);

nexttile;
plot(time_full, u_full_contact(2,:), 'b-', 'LineWidth', 1.1); hold on;
plot(time_cb, u_cb_contact(2,:), 'r--', 'LineWidth', 1.1);
yline(+wall_gap, 'k--', 'LineWidth', 1.0);
yline(-wall_gap, 'k--', 'LineWidth', 1.0);
grid on;
set(gca, 'FontSize', 14, 'LooseInset', max(get(gca, 'TightInset'), 0.01));
xlabel('时间 (s)', 'FontSize', 14);
ylabel('u_{z,129} (m)', 'FontSize', 14);
legend('全阶', 'CB', '上墙', '下墙', 'Location', 'best', 'FontSize', 10);
title('节点 129 的 z 向位移', 'FontSize', 14);

nexttile;
plot(time_full, u_full_force, 'b-', 'LineWidth', 1.1); hold on;
plot(time_cb, u_cb_force, 'r--', 'LineWidth', 1.1);
grid on;
set(gca, 'FontSize', 14, 'LooseInset', max(get(gca, 'TightInset'), 0.01));
xlabel('时间 (s)', 'FontSize', 14);
ylabel('u_{force} (m)', 'FontSize', 14);
legend('全阶', 'CB', 'Location', 'best', 'FontSize', 10);
title('激励节点位移', 'FontSize', 14);


function [alpha, beta_r, omega_keep] = estimate_rayleigh_damping(M, K, zeta_target)
    lam = eigs(K, M, 4, 'sm');
    omega = sqrt(real(lam));
    omega = sort(omega);
    omega_keep = omega(1:2);
    A = [1/(2*omega_keep(1)), omega_keep(1)/2; ...
         1/(2*omega_keep(2)), omega_keep(2)/2];
    x = A \ zeta_target(:);
    alpha = max(real(x(1)), 0);
    beta_r = max(real(x(2)), 0);
end


function E = compute_energy(M, K, u_hist, v_hist)
    Ku = K * u_hist;
    Mv = M * v_hist;
    E = 0.5 * sum(u_hist .* Ku, 1) + 0.5 * sum(v_hist .* Mv, 1);
end


function W = compute_external_work(F, time, u_hist, force_dof)
    nt = numel(time);
    W = zeros(1, nt);
    for k = 1:nt-1
        f_k = F(time(k));
        f_k1 = F(time(k+1));
        du = u_hist(:, k+1) - u_hist(:, k);
        dW = 0.5 * (f_k(force_dof) + f_k1(force_dof)) * du(force_dof);
        W(k+1) = W(k) + real(dW);
    end
end


function [force_dof, force_node, f1] = select_pulse_force_dof(M, K, free_dofs)
    [mode1, omega1] = eigs(K, M, 1, 'sm');
    mode1 = real(mode1);
    omega1 = sqrt(real(omega1));
    f1 = omega1 / (2*pi);

    z_mask = mod(free_dofs, 6) == 3;
    z_red_dofs = find(z_mask);
    if isempty(z_red_dofs)
        error('未找到可用于脉冲激励的 z 向自由度。');
    end

    [~, idx] = max(abs(mode1(z_red_dofs)));
    force_dof = z_red_dofs(idx);
    force_node = ceil(free_dofs(force_dof) / 6);
end


function f = half_sine_pulse_train_force(t, nd, dof, F0, pulse_period, pulse_width)
    f = zeros(nd, 1);
    phase = mod(t, pulse_period);
    if phase >= 0 && phase <= pulse_width
        f(dof) = F0 * sin(pi * phase / pulse_width);
    end
end


function [M, K] = load_mass_stiffness_local()
    script_dir = fileparts(mfilename('fullpath'));
    data_file = fullfile(script_dir, 'mass_stiffness.mat');
    data = load(data_file, 'M', 'K');
    M = data.M;
    K = data.K;
end


function fixed_dofs = identify_fixed_boundary_dofs(K)
    kdiag = abs(full(diag(K)));
    fixed_dofs = find(kdiag > 1e30);
end


function [Mred, Kred, dof_map, free_dofs] = remove_dofs(M, K, fixed_dofs)
    nd = size(M, 1);
    fixed_dofs = unique(fixed_dofs(:), 'stable');
    free_dofs = setdiff((1:nd)', fixed_dofs, 'stable');
    Mred = M(free_dofs, free_dofs);
    Kred = K(free_dofs, free_dofs);
    dof_map = zeros(nd, 1);
    dof_map(free_dofs) = 1:numel(free_dofs);
end


function dofs = node_dofs_full(nodes)
    nodes = nodes(:);
    dofs = zeros(numel(nodes) * 6, 1);
    for i = 1:numel(nodes)
        base = (nodes(i) - 1) * 6;
        dofs((i-1)*6 + (1:6)) = (base + (1:6)).';
    end
end
