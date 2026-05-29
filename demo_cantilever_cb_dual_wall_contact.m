% 二维悬臂梁（左端固支、右端自由）
% 自由端上下各 0.1 m 刚性墙，外力驱动上下运动并发生碰撞。
% 使用 CB + Newmark + 速度约束LCP（含阻尼）耦合算法。

clear; clc; close all;

%% 1) 有限元模型（二维欧拉梁单元，每节点2自由度: uy, rz）
E = 2.1e11;        % Pa
rho = 7800;        % kg/m^3
b = 0.02;          % m
h = 0.01;          % m
A = b*h;           % m^2
I = b*h^3/12;      % m^4
L = 1.0;           % m
nel = 20;          % 单元数

[M, K, tip_dofs, tip_uy_dof] = build_cantilever_beam2d(E, I, A, rho, L, nel);
nd = size(M, 1);

% Rayleigh 阻尼
alpha = 0.05;
beta_r = 1e-4;
C = alpha*M + beta_r*K;


%% 2) 外力（自由端竖向简谐）
% 先估算第一频率，选近共振激励以触发上下碰撞。
lam = eigs(K, M, 3, 'sm');
omega = sqrt(real(lam));
omega = sort(omega);
f1 = omega(1)/(2*pi);

F0 = 150;                 % N
fexc = 0.9 * f1;          % Hz

F = @(t) tip_vertical_force(t, nd, tip_uy_dof, F0, fexc);

%% 3) 时间积分参数与初值
u0 = zeros(nd,1);
v0 = zeros(nd,1);

dt_list = [1e-4, 1e-5, 1e-6];
T = 1.0;
beta_nm = 1/4;
gamma_nm = 1/2;

%% 4) 双侧刚性墙接触约束（上下均距自由端 0.1 m）
wall = 0.1;

% 取 uy 向上为正：
% 上墙: uy <= +0.1  -> g1 = 0.1 - uy >= 0
% 下墙: uy >= -0.1  -> g2 = 0.1 + uy >= 0
contact = struct();
contact.C = sparse(2, nd);
contact.C(1, tip_uy_dof) = -1;
contact.C(2, tip_uy_dof) =  1;
contact.B = contact.C';
contact.gap = [wall; wall];
contact.z0 = [];
contact.continueOnFail = false;
contact.e = 1.0;
contact.theta = 0.0;
contact.gapTol = 1e-10;
contact.projectPosition = true;

%% 5) CB 参数
% 将最右端节点两组自由度作为边界自由度参与冲击
boundary_dofs = tip_dofs(:);
k_keep = 6;

%% 6) 对不同 dt 求解（CB + 阻尼冲量LCP）
n_dt = numel(dt_list);
time_all = cell(n_dt,1);
tip_u_all = cell(n_dt,1);
up_count_all = zeros(n_dt,1);
down_count_all = zeros(n_dt,1);
active_steps_all = zeros(n_dt,1);
ok_all = false(n_dt,1);
cb_info_ref = [];

fprintf('f1 = %.3f Hz, fexc = %.3f Hz, F0 = %.1f N\n', f1, fexc, F0);
for i = 1:n_dt
    dt = dt_list(i);
    try
        [u_hist, ~, ~, time, ~, gap_hist, lcp_info, cb_info] = ...
            newmark_solver_lcp_impulse_damped_cb( ...
            M, K, C, F, dt, T, u0, v0, beta_nm, gamma_nm, contact, boundary_dofs, k_keep);

        tip_u = u_hist(tip_uy_dof, :);
        up_contact = sum(diff(gap_hist(1,:) <= 1e-8) > 0);
        down_contact = sum(diff(gap_hist(2,:) <= 1e-8) > 0);

        time_all{i} = time;
        tip_u_all{i} = tip_u;
        up_count_all(i) = up_contact;
        down_count_all(i) = down_contact;
        active_steps_all(i) = nnz(lcp_info.active);
        ok_all(i) = true;

        if isempty(cb_info_ref)
            cb_info_ref = cb_info;
            fprintf('CB reduced DOF = %d (boundary=%d, kept modes=%d)\n', ...
                size(cb_info.Mr,1), numel(boundary_dofs), cb_info.k_used);
        end

        fprintf('[dt=%.4g] tip max/min = %.4f / %.4f m, upper=%d, lower=%d, active=%d\n', ...
            dt, max(tip_u), min(tip_u), up_contact, down_contact, active_steps_all(i));
    catch ME
        fprintf('[dt=%.4g] FAILED: %s\n', dt, ME.message);
    end
end

%% 7) 绘图：对比不同 dt 下的自由端位移响应（单图）
figure('Color', 'w', 'Position', [100 100 1200 500]);
hold on;
colors = lines(n_dt);
for i = 1:n_dt
    if ok_all(i)
        plot(time_all{i}, tip_u_all{i}, '-', 'LineWidth', 1.3, 'Color', colors(i,:));
    end
end
yline(+wall, 'r--', 'LineWidth', 1.0);
yline(-wall, 'r--', 'LineWidth', 1.0);
grid on;
xlabel('time (s)');
ylabel('u_{tip,y} (m)');

legend_entries = cell(0,1);
for i = 1:n_dt
    if ok_all(i)
        legend_entries{end+1,1} = sprintf('dt = %.0e, active=%d', dt_list(i), active_steps_all(i)); %#ok<AGROW>
    end
end
legend_entries{end+1,1} = 'upper wall'; %#ok<AGROW>
legend_entries{end+1,1} = 'lower wall'; %#ok<AGROW>
legend(legend_entries, 'Location', 'best');

if ~isempty(cb_info_ref)
    title(sprintf('Tip response comparison: dt=1e-4/1e-5/1e-6 (CB+Newmark+LCP, e=%.2f, k=%d)', ...
        contact.e, cb_info_ref.k_used));
else
    title('Tip response comparison: dt=1e-4/1e-5/1e-6');
end


function f = tip_vertical_force(t, nd, tip_uy_dof, F0, fexc)
    f = zeros(nd,1);
    f(tip_uy_dof) = F0 * sin(2*pi*fexc*t);
end


function [M, K, tip_dofs, tip_uy_dof] = build_cantilever_beam2d(E, I, A, rho, L, nel)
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

    % 左端固支：节点1的 uy, rz 固定
    fixed = [1, 2];
    free = setdiff((1:ndof_full)', fixed, 'stable');

    K = K_full(free, free);
    M = M_full(free, free);

    % 右端节点两组自由度（在约束后的自由度编号）
    tip_full = [2*nn-1; 2*nn];
    tip_dofs = zeros(2,1);
    for i = 1:2
        tip_dofs(i) = find(free == tip_full(i), 1, 'first');
    end

    % 右端竖向自由度
    tip_uy_dof = tip_dofs(1);
end


function [Ke, Me] = beam2d_element_matrices(E, I, A, rho, L)
    % 二维欧拉梁单元（弯曲），每节点自由度为 [uy, rz]。
    EI = E*I;

    Ke = [ ...
       12*EI/L^3,    6*EI/L^2,   -12*EI/L^3,    6*EI/L^2; ...
        6*EI/L^2,      4*EI/L,    -6*EI/L^2,      2*EI/L; ...
      -12*EI/L^3,   -6*EI/L^2,    12*EI/L^3,   -6*EI/L^2; ...
        6*EI/L^2,      2*EI/L,    -6*EI/L^2,      4*EI/L];

    % 一致质量矩阵（弯曲项）
    m = rho*A*L;
    Me = m/420 * [ ...
        156,     22*L,    54,    -13*L; ...
        22*L,   4*L^2,  13*L,   -3*L^2; ...
        54,      13*L,   156,    -22*L; ...
       -13*L,  -3*L^2, -22*L,   4*L^2];
end
