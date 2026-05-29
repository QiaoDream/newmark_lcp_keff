% 二维悬臂梁：有外力、有阻尼、双侧碰撞
% 1) 将结构按多个子结构接口进行划分
% 2) 对比全阶模型与 CB 降阶模型（dt 固定为 1e-5）
% 3) 接触区域取最右侧两个单元对应节点
% 4) 输出尖端位移对比、自由度规模、能量误差与计算耗时

clear; clc; close all;

%% 1) 二维梁有限元建模（每节点自由度：[uy, rz]）
E = 2.1e11;        % 杨氏模量 (Pa)
rho = 7800;        % 密度 (kg/m^3)
b = 0.02;          % 截面宽度 (m)
h = 0.01;          % 截面高度 (m)
A = b*h;           % 截面积 (m^2)
I = b*h^3/12;      % 截面惯性矩 (m^4)
L = 1.0;           % 梁长 (m)
nel = 50;          % 单元数

[M, K, tip_dofs, tip_uy_dof, node2free] = build_cantilever_beam2d(E, I, A, rho, L, nel);
nd = size(M, 1);

% Rayleigh 阻尼
alpha = 0.05;
beta_r = 1e-4;
C = alpha*M + beta_r*K;

%% 2) 近共振外力（自由端竖向简谐）
lam = eigs(K, M, 3, 'sm');
omega = sqrt(real(lam));
omega = sort(omega);
f1 = omega(1)/(2*pi);

F0 = 150;           % 力幅值 (N)
fexc = 0.9 * f1;    % 近共振频率 (Hz)
F = @(t) tip_vertical_force(t, nd, tip_uy_dof, F0, fexc);

%% 3) 时间积分参数
u0 = zeros(nd,1);
v0 = zeros(nd,1);
dt = 1e-5;
T = 1.0;
beta_nm = 1/4;
gamma_nm = 1/2;

%% 4) 接触约束：最右边两个单元参与碰撞
% 右侧两个单元为 (nel-1) 与 nel，对应节点为 [nel-1, nel, nel+1]
wall = 0.1;
contact_nodes = (nel-1):(nel+1);
contact_uy_dofs = zeros(numel(contact_nodes),1);
for i = 1:numel(contact_nodes)
    n = contact_nodes(i);
    contact_uy_dofs(i) = node2free(n, 1);
end

% 每个接触节点设置上下两侧刚性墙约束：
% 上墙: g_up = wall - uy >= 0  -> C=-1
% 下墙: g_dn = wall + uy >= 0  -> C=+1
nc = 2 * numel(contact_uy_dofs);
C_contact = sparse(nc, nd);
gap_vec = wall * ones(nc,1);
for i = 1:numel(contact_uy_dofs)
    iu = contact_uy_dofs(i);
    C_contact(2*i-1, iu) = -1;
    C_contact(2*i,   iu) =  1;
end

contact = struct();
contact.C = C_contact;
contact.B = C_contact';
contact.gap = gap_vec;
contact.z0 = [];
contact.continueOnFail = false;
contact.e = 1.0;
contact.theta = 0.0;
contact.gapTol = 1e-10;
contact.projectPosition = true;

%% 5) 多子结构划分（用于确定 CB 边界接口）
% 这里按梁长均分子结构，并将子结构接口节点全部作为 CB 边界节点。
n_sub = 4;
sub_elem_edges = round(linspace(0, nel, n_sub+1));
interface_nodes = sub_elem_edges + 1;      % 接口节点（含两端）

% 左端节点固定，不参与自由度；右端与中间接口作为边界
boundary_nodes = unique([interface_nodes(2:end), contact_nodes], 'stable');
boundary_dofs = [];
for i = 1:numel(boundary_nodes)
    n = boundary_nodes(i);
    dofs = node2free(n, :);
    dofs = dofs(dofs > 0);
    boundary_dofs = [boundary_dofs; dofs(:)]; %#ok<AGROW>
end
boundary_dofs = unique(boundary_dofs, 'stable');

% 每个子结构保留的固定界面模态数（当前求解器中作为总的保留模态数）
k_keep = 20;

fprintf('第一阶频率 f1 = %.3f Hz, 激励频率 fexc = %.3f Hz\n', f1, fexc);
fprintf('子结构数量 = %d, 接口节点数 = %d\n', n_sub, numel(boundary_nodes));
fprintf('接触节点 = [%s]\n', num2str(contact_nodes));
fprintf('接触约束数 = %d\n', nc);

%% 6) 全阶模型求解
tic;
[u_full, v_full, ~, time_full, ~, ~, lcp_full] = ...
    newmark_solver_lcp_impulse_damped(M, C, K, F, dt, T, u0, v0, beta_nm, gamma_nm, contact);
t_full = toc;

%% 7) 降阶模型求解（CB）
tic;
[u_red, v_red, ~, time_red, ~, ~, lcp_red, cb_info] = ...
    newmark_solver_lcp_impulse_damped_cb( ...
    M, K, C, F, dt, T, u0, v0, beta_nm, gamma_nm, contact, boundary_dofs, k_keep);
t_red = toc;

%% 8) 精度与效率评估
% 尖端位移
utip_full = u_full(tip_uy_dof, :);
utip_red = u_red(tip_uy_dof, :);

% 全局相对位移误差（尖端）
err_tip = sqrt(sum((utip_red - utip_full).^2) / max(sum(utip_full.^2), 1e-16));

% 机械能时间历程
E_full = compute_energy(M, K, u_full, v_full);
E_red = compute_energy(M, K, u_red, v_red);

% 能量相对误差：时间点逐点相对误差 + 全局 L2 相对误差
errE_t = abs(E_red - E_full) ./ max(abs(E_full), 1e-12);
errE_global = sqrt(sum((E_red - E_full).^2) / max(sum(E_full.^2), 1e-16));
errE_max = max(errE_t);

% 自由度统计
nd_full = nd;
nd_red = size(cb_info.Mr, 1);
reduction_ratio = nd_red / nd_full;

% 速度提升
speedup = t_full / max(t_red, 1e-12);

%% 9) 输出结果
fprintf('\n================ 结果汇总 ================\n');
fprintf('全阶自由度 nd_full = %d\n', nd_full);
fprintf('降阶自由度 nd_red  = %d\n', nd_red);
fprintf('降阶比例 nd_red/nd_full = %.4f\n', reduction_ratio);
fprintf('全阶耗时 t_full = %.4f s\n', t_full);
fprintf('降阶耗时 t_red  = %.4f s\n', t_red);
fprintf('速度提升 t_full/t_red = %.2f 倍\n', speedup);
fprintf('尖端位移全局相对误差 = %.6e\n', err_tip);
fprintf('能量全局相对误差     = %.6e\n', errE_global);
fprintf('能量最大相对误差     = %.6e\n', errE_max);
fprintf('全阶接触激活步数 = %d\n', nnz(lcp_full.active));
fprintf('降阶接触激活步数 = %d\n', nnz(lcp_red.active));
fprintf('==========================================\n');

%% 10) 绘图：尖端位移对比 + 能量误差
figure('Color', 'w', 'Position', [100 100 1100 620]);

subplot(2,1,1);
plot(time_full, utip_full, 'b-', 'LineWidth', 1.3); hold on;
plot(time_red, utip_red, 'r--', 'LineWidth', 1.2);
yline(+wall, 'k--', 'LineWidth', 1.0);
yline(-wall, 'k--', 'LineWidth', 1.0);
grid on;
xlabel('time (s)');
ylabel('u_{tip,y} (m)');
legend('全阶', '降阶', '上墙', '下墙', 'Location', 'best');
title('尖端位移响应：全阶 vs 降阶');

subplot(2,1,2);
semilogy(time_full, errE_t, 'm-', 'LineWidth', 1.2);
grid on;
xlabel('time (s)');
ylabel('相对能量误差');
title(sprintf('能量误差历程（全局误差=%.2e, 最大误差=%.2e）', errE_global, errE_max));


function f = tip_vertical_force(t, nd, tip_uy_dof, F0, fexc)
    f = zeros(nd,1);
    f(tip_uy_dof) = F0 * sin(2*pi*fexc*t);
end


function E = compute_energy(M, K, u_hist, v_hist)
    Ku = K * u_hist;
    Mv = M * v_hist;
    E = 0.5 * sum(u_hist .* Ku, 1) + 0.5 * sum(v_hist .* Mv, 1);
end


function [M, K, tip_dofs, tip_uy_dof, node2free] = build_cantilever_beam2d(E, I, A, rho, L, nel)
    nn = nel + 1;
    ndof_full = 2 * nn;

    K_full = sparse(ndof_full, ndof_full);
    M_full = sparse(ndof_full, ndof_full);

    le = L / nel;
    [Ke, Me] = beam2d_element_matrices(E, I, A, rho, le);

    for e = 1:nel
        n1 = e;
        n2 = e + 1;
        idx = [2*n1-1, 2*n1, 2*n2-1, 2*n2];
        K_full(idx, idx) = K_full(idx, idx) + Ke;
        M_full(idx, idx) = M_full(idx, idx) + Me;
    end

    % 左端固支：节点 1 的 [uy, rz] 固定
    fixed = [1, 2];
    free = setdiff((1:ndof_full)', fixed, 'stable');

    K = K_full(free, free);
    M = M_full(free, free);

    % 节点到自由度编号映射（固定自由度记为 0）
    node2free = zeros(nn, 2);
    for n = 1:nn
        full_uy = 2*n-1;
        full_rz = 2*n;
        id_uy = find(free == full_uy, 1, 'first');
        id_rz = find(free == full_rz, 1, 'first');
        if ~isempty(id_uy)
            node2free(n,1) = id_uy;
        end
        if ~isempty(id_rz)
            node2free(n,2) = id_rz;
        end
    end

    % 右端节点自由度
    tip_dofs = node2free(nn, :).';
    tip_uy_dof = tip_dofs(1);
end


function [Ke, Me] = beam2d_element_matrices(E, I, A, rho, L)
    % 二维欧拉梁单元（弯曲）刚度与一致质量矩阵
    EI = E * I;

    Ke = [ ...
       12*EI/L^3,    6*EI/L^2,   -12*EI/L^3,    6*EI/L^2; ...
        6*EI/L^2,      4*EI/L,    -6*EI/L^2,      2*EI/L; ...
      -12*EI/L^3,   -6*EI/L^2,    12*EI/L^3,   -6*EI/L^2; ...
        6*EI/L^2,      2*EI/L,    -6*EI/L^2,      4*EI/L];

    m = rho * A * L;
    Me = m/420 * [ ...
        156,     22*L,    54,    -13*L; ...
        22*L,   4*L^2,  13*L,   -3*L^2; ...
        54,      13*L,   156,    -22*L; ...
       -13*L,  -3*L^2, -22*L,   4*L^2];
end
