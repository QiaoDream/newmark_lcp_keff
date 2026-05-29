% 三维板：简谐力 — 全阶 vs CB 降阶对比（仿照 demo_plate_clamp_collision_compare）
% 在与脉冲算例相同的 z 向自由度施加 F0*sin(omega*t)；双侧墙 Keff-LCP。
% 数据：mass_stiffness.mat

clear; clc; close all;

%% 参数（与 plate_harmonic_full / plate_harmonic_cb 一致）
F0 = 100.0;
f_exc = [];         % 激励频率 Hz；空则取第一阶 f1
k_keep = 200;
dt = 1e-4;
T = 0.1;

%% 1) 矩阵
[M0, K0] = load_mass_stiffness_local();
fixed_dofs_full = identify_fixed_boundary_dofs(K0);
[M, K, dof_map, free_dofs] = remove_dofs(M0, K0, fixed_dofs_full);
nd = size(M, 1);

fprintf('读取完成：原始自由度 = %d，消元后 = %d\n', size(M0, 1), nd);

%% 2) Rayleigh 阻尼
zeta_target = [0.0001, 0.001];
[alpha, beta_r, omega_est] = estimate_rayleigh_damping(M, K, zeta_target);
C = alpha * M + beta_r * K;

fprintf('Rayleigh：alpha = %.6e, beta = %.6e\n', alpha, beta_r);

%% 3) 简谐力
[force_dof, force_node, f1] = select_pulse_force_dof(M, K, free_dofs);
if isempty(f_exc)
    f_exc = f1;
end
omega_exc = 2 * pi * f_exc *15;
F = @(t) harmonic_force(t, nd, force_dof, F0, omega_exc);

fprintf('简谐力节点 = %d, 全局 DOF = %d, F0 = %.6e N, f_exc = %.6f Hz\n', ...
    force_node, free_dofs(force_dof), F0, f_exc);

%% 4) 初值
u0 = zeros(nd, 1);
v0 = zeros(nd, 1);
beta_nm = 1/4;
gamma_nm = 1/2;

%% 5) 接触
contact_dofs_full = [63; 129];
contact_dofs = dof_map(contact_dofs_full);
if any(contact_dofs == 0)
    error('接触自由度映射失败。');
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
fprintf('开始全阶简谐力...\n');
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
clear u_full v_full lcp_full

%% 7) CB
contact_nodes = [11; 22];
boundary_nodes = unique([contact_nodes(:); force_node], 'stable');
boundary_dofs_full = node_dofs_full(boundary_nodes);
boundary_dofs = dof_map(boundary_dofs_full);
if any(boundary_dofs == 0)
    error('CB 边界映射失败。');
end
boundary_dofs = unique(boundary_dofs(:), 'stable');

fprintf('CB 边界节点 = [%s], k_keep = %d\n', num2str(boundary_nodes.'), k_keep);

fprintf('开始 CB 简谐力...\n');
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
err_contact_1 = rel_l2_err(u_cb_contact(1,:), u_full_contact(1,:));
err_contact_2 = rel_l2_err(u_cb_contact(2,:), u_full_contact(2,:));
err_force = rel_l2_err(u_cb_force, u_full_force);

nd_red = size(cb_info.Mr, 1);
speedup = t_full / max(t_cb, 1e-12);

fprintf('\n================ 简谐力 全阶 vs CB ================\n');
fprintf('F0 = %.6e N, f_exc = %.6f Hz | wall_gap = %.6e\n', F0, f_exc, wall_gap);
fprintf('nd = %d, nd_red = %d, t_full = %.4f s, t_cb = %.4f s, 加速比 = %.2f\n', ...
    nd, nd_red, t_full, t_cb, speedup);
fprintf('接触 DOF1/2 相对 L2 误差 = %.6e, %.6e\n', err_contact_1, err_contact_2);
fprintf('激励 DOF 相对 L2 误差 = %.6e\n', err_force);
fprintf('能量残差（全阶/降阶）= %.6e / %.6e\n', full_energy_err, cb_energy_err);
fprintf('接触激活步数：全阶 %d, 降阶 %d\n', full_active_steps, nnz(lcp_cb.active));
fprintf('==================================================\n');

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
xlabel('时间 (s)', 'FontSize', 14); ylabel('u_{z,63} (m)', 'FontSize', 14);
legend('全阶', 'CB', '上墙', '下墙', 'Location', 'best', 'FontSize', 10);
title('节点 63 z 向位移', 'FontSize', 14);

nexttile;
plot(time_full, u_full_contact(2,:), 'b-', 'LineWidth', 1.1); hold on;
plot(time_cb, u_cb_contact(2,:), 'r--', 'LineWidth', 1.1);
yline(+wall_gap, 'k--', 'LineWidth', 1.0);
yline(-wall_gap, 'k--', 'LineWidth', 1.0);
grid on;
set(gca, 'FontSize', 14, 'LooseInset', max(get(gca, 'TightInset'), 0.01));
xlabel('时间 (s)', 'FontSize', 14); ylabel('u_{z,129} (m)', 'FontSize', 14);
legend('全阶', 'CB', '上墙', '下墙', 'Location', 'best', 'FontSize', 10);
title('节点 129 z 向位移', 'FontSize', 14);

nexttile;
plot(time_full, u_full_force, 'b-', 'LineWidth', 1.1); hold on;
plot(time_cb, u_cb_force, 'r--', 'LineWidth', 1.1);
grid on;
set(gca, 'FontSize', 14, 'LooseInset', max(get(gca, 'TightInset'), 0.01));
xlabel('时间 (s)', 'FontSize', 14); ylabel('u_{force} (m)', 'FontSize', 14);
legend('全阶', 'CB', 'Location', 'best', 'FontSize', 10);
title(sprintf('激励节点位移（节点 %d）', force_node), 'FontSize', 14);


function r = rel_l2_err(a, b)
    r = sqrt(sum((a(:) - b(:)).^2)) / max(sqrt(sum(b(:).^2)), 1e-16);
end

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
        error('未找到 z 向自由度。');
    end
    [~, idx] = max(abs(mode1(z_red_dofs)));
    force_dof = z_red_dofs(idx);
    force_node = ceil(free_dofs(force_dof) / 6);
end

function f = harmonic_force(t, nd, dof, F0, omega)
    f = zeros(nd, 1);
    f(dof) = F0 * cos(omega * t);
end

function [M, K] = load_mass_stiffness_local()
    script_dir = fileparts(mfilename('fullpath'));
    data = load(fullfile(script_dir, 'mass_stiffness.mat'), 'M', 'K');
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
