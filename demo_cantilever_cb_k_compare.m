% 比较 CB 降阶中不同保留模态数 k 对悬臂梁自由端响应的影响
% 基于 demo_cantilever_cb_dual_wall_contact.m，固定 dt=1e-5，k = [6,20,100]

clear; clc; close all;

%% 1) 有限元模型（与原示例一致）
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

%% 2) 外力（自由端竖向简谐，与原程序相同）
lam = eigs(K, M, 3, 'sm');
omega = sqrt(real(lam));
omega = sort(omega);
f1 = omega(1)/(2*pi);

F0 = 150;                 % N
fexc = 0.9 * f1;          % Hz

F = @(t) tip_vertical_force(t, nd, tip_uy_dof, F0, fexc);

%% 3) 时间积分参数与初值（固定 dt = 1e-5）
u0 = zeros(nd,1);
v0 = zeros(nd,1);

dt = 1e-5;
T = 1.0;
beta_nm = 1/4;
gamma_nm = 1/2;

%% 4) 双侧刚性墙接触约束（与原程序一致）
wall = 0.1;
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

%% 5) k 值列表
k_list = [6, 20, 100];
n_k = numel(k_list);

time_cell = cell(n_k,1);
tip_u_cell = cell(n_k,1);
ok = false(n_k,1);
cb_info_ref = [];

fprintf('Running CB k-compare: dt=%.0e, k = [%s]\n', dt, num2str(k_list));
for idx = 1:n_k
    k_keep = k_list(idx);
    try
        [u_hist, ~, ~, time, ~, gap_hist, lcp_info, cb_info] = ...
            newmark_solver_lcp_impulse_damped_cb( ...
            M, K, C, F, dt, T, u0, v0, beta_nm, gamma_nm, contact, tip_dofs(:), k_keep);

        time_cell{idx} = time;
        tip_u_cell{idx} = u_hist(tip_uy_dof, :);
        ok(idx) = true;
        if isempty(cb_info_ref)
            cb_info_ref = cb_info;
            fprintf('Reference CB reduced DOF = %d (k_used=%d)\n', size(cb_info.Mr,1), cb_info.k_used);
        end
        fprintf('[k=%d] finished, tip max=%.4f, min=%.4f, active steps=%d\n', ...
            k_keep, max(tip_u_cell{idx}), min(tip_u_cell{idx}), nnz(lcp_info.active));
    catch ME
        fprintf('[k=%d] FAILED: %s\n', k_keep, ME.message);
    end
end

%% 6) 绘图对比
figure('Color','w','Position',[100 100 1000 450]); hold on;
colors = lines(n_k);
for idx = 1:n_k
    if ok(idx)
        plot(time_cell{idx}, tip_u_cell{idx}, 'LineWidth', 1.3, 'Color', colors(idx,:));
    end
end
yline(+wall, 'r--');
yline(-wall, 'r--');
grid on; xlabel('time (s)'); ylabel('u_{tip,y} (m)');
legend_entries = {};
for idx = 1:n_k
    if ok(idx)
        legend_entries{end+1} = sprintf('k = %d', k_list(idx)); %#ok<AGROW>
    else
        legend_entries{end+1} = sprintf('k = %d (fail)', k_list(idx)); %#ok<AGROW>
    end
end
legend_entries{end+1} = 'upper wall';
legend_entries{end+1} = 'lower wall';
legend(legend_entries,'Location','best');
if ~isempty(cb_info_ref)
    title(sprintf('Tip response vs k (dt=1e-5), CB k_used=%d', cb_info_ref.k_used));
else
    title('Tip response vs k (dt=1e-5)');
end

% optionally save
saveas(gcf, 'cb_k_compare_dt1e-5.png');

%% helper functions
function f = tip_vertical_force(t, nd, tip_uy_dof, F0, fexc)
    f = zeros(nd,1);
    f(tip_uy_dof) = F0 * sin(2*pi*fexc*t);
end

% build_cantilever_beam2d and beam2d_element_matrices copied from original demo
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

    fixed = [1, 2];
    free = setdiff((1:ndof_full)', fixed, 'stable');

    K = K_full(free, free);
    M = M_full(free, free);

    tip_full = [2*nn-1; 2*nn];
    tip_dofs = zeros(2,1);
    for i = 1:2
        tip_dofs(i) = find(free == tip_full(i), 1, 'first');
    end

    tip_uy_dof = tip_dofs(1);
end

function [Ke, Me] = beam2d_element_matrices(E, I, A, rho, L)
    EI = E*I;

    Ke = [ ...
       12*EI/L^3,    6*EI/L^2,   -12*EI/L^3,    6*EI/L^2; ...
        6*EI/L^2,      4*EI/L,    -6*EI/L^2,      2*EI/L; ...
      -12*EI/L^3,   -6*EI/L^2,    12*EI/L^3,   -6*EI/L^2; ...
        6*EI/L^2,      2*EI/L,    -6*EI/L^2,      4*EI/L];

    m = rho*A*L;
    Me = m/420 * [ ...
        156,     22*L,    54,    -13*L; ...
        22*L,   4*L^2,  13*L,   -3*L^2; ...
        54,      13*L,   156,    -22*L; ...
       -13*L,  -3*L^2, -22*L,   4*L^2];
end
