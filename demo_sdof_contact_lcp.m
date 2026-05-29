% 单自由度弹簧-物块-刚性墙模型示例
% 同一工况对比两种接触求解器：
% 1) 位移 LCP（现有求解器）
% 2) Keff-LCP（基于有效刚度矩阵的接触求解器）
%
% 模型：平衡位置 u=0，右墙在 u=0.1 m，右向为正。
% 初始条件：u0=0, v0=+1 m/s。

clear; clc; close all;

% 1) 系统参数：m*u'' + k*u = f(t) + 接触项
% 取较软弹簧，使自由振幅 A = v0/wn 可超过 0.1 m。
m = 1.0;
k = 100.0;
M = m;
K = k;
Cd = 0.0;

% 外激励：无外力，仅由初始条件驱动
F = 0.0;

% Newmark 参数（常加速度法）
dt = 1e-5;
T = 2.0;
beta = 1/4;
gamma = 1/2;

% 初值（平衡位置给定正向初速度）
u0 = 0.0;
v0 = 5.0;

% 2) 接触约束：右墙在 u = 0.1 m，故要求 u <= 0.1
% 写成互补形式 g = 0.1 - u >= 0，即 C = -1, gap = 0.1
% 接触反力应指向左侧（负方向），因此 B = -1
contact = struct();
contact.C = -1;
contact.B = -1;
contact.gap = 0.1;
contact.z0 = [];
contact.continueOnFail = false;
contact.e = 1.0;       
contact.theta = 1.0;   
contact.gapTol = 1e-10;
contact.projectPosition = true;
contact.useVelocityImpulseLCP = true;  

% 3) 选择位移 LCP 求解器（兼容两种命名）
if exist('newmarksolverlcp', 'file') == 2
    solver_disp = @newmarksolverlcp;
elseif exist('newmark_solver_lcp', 'file') == 2
    solver_disp = @newmark_solver_lcp;
else
    error(['Cannot find displacement LCP solver. Expect ' ...
           'newmark_solver_lcp.m or callable newmarksolverlcp.']);
end

if exist('newmark_solver_lcp_impulse_damped_keff', 'file') == 2
    solver_keff = @newmark_solver_lcp_impulse_damped_keff;
else
    error('Cannot find Keff LCP solver: newmark_solver_lcp_impulse_damped_keff.m');
end

% 4) 分别求解
[u_disp, v_disp, ~, time] = ...
    solver_disp(M, K, F, dt, T, u0, v0, beta, gamma, contact);

[u_keff, v_keff, ~, ~] = ...
    solver_keff(M, Cd, K, F, dt, T, u0, v0, beta, gamma, contact);

% 5) 解析分段解（碰前/碰后分段并拼接）
[u_ana, v_ana, impact_times] = analytical_sdof_wall_piecewise( ...
    time, m, k, u0, v0, contact.gap, contact.e);

% 6) 能量检查（理想刚墙不储能，系统总能量不应在碰撞后增长）
E0 = 0.5*m*(v0^2) + 0.5*k*(u0^2);
E_disp = 0.5*m*(v_disp.^2) + 0.5*k*(u_disp.^2);
E_keff = 0.5*m*(v_keff.^2) + 0.5*k*(u_keff.^2);
E_ana = 0.5*m*(v_ana.^2) + 0.5*k*(u_ana.^2);

idx_hit_disp = find(u_disp >= 0.1 - 1e-6, 1, 'first');
idx_hit_keff = find(u_keff >= 0.1 - 1e-6, 1, 'first');

if isempty(idx_hit_disp)
    max_ratio_disp = max(E_disp)/E0;
else
    max_ratio_disp = max(E_disp(idx_hit_disp:end))/E0;
end

if isempty(idx_hit_keff)
    max_ratio_keff = max(E_keff)/E0;
else
    max_ratio_keff = max(E_keff(idx_hit_keff:end))/E0;
end

fprintf('E0 = %.6f\n', E0);
fprintf('位移约束 LCP:  碰后最大能量/E0 = %.6f\n', max_ratio_disp);
fprintf('Keff LCP:  碰后最大能量/E0 = %.6f\n', max_ratio_keff);
fprintf('解析分段解:  碰后最大能量/E0 = %.6f\n', max(E_ana)/E0);
fprintf('解析解碰撞次数（仿真窗口内） = %d\n', length(impact_times));

% 7) 位移与速度响应对比：位移级/冲量级/解析分段
figure('Color','w','Position',[120 120 900 520]);

subplot(2,1,1);
plot(time, u_disp, 'b-', 'LineWidth', 1.2); hold on;
plot(time, u_keff, 'r-', 'LineWidth', 1.2);
plot(time, u_ana, 'k--', 'LineWidth', 1.4);
yline(0.1, 'k--', 'LineWidth', 1.0);
grid on;
ylabel('u(t)');
title(sprintf('位移响应对比 (e = %.3f)', contact.e));
legend('位移约束 LCP', 'keff LCP', '解析分段解', '墙位置', 'Location', 'best');

subplot(2,1,2);
plot(time, v_disp, 'b-', 'LineWidth', 1.2); hold on;
plot(time, v_keff, 'r-', 'LineWidth', 1.2);
plot(time, v_ana, 'k--', 'LineWidth', 1.4);
yline(0, 'k--', 'LineWidth', 1.0);
grid on;
xlabel('time (s)');
ylabel('v(t)');
title(sprintf('速度响应对比 (e = %.3f)', contact.e));
legend('位移约束 LCP', 'keff LCP', '解析分段解', 'v=0', 'Location', 'best');

% 8) 能量响应对比
figure('Color','w','Position',[150 150 900 350]);
plot(time, E_disp, 'LineWidth', 1.3); hold on;
plot(time, E_keff, 'LineWidth', 1.3);
plot(time, E_ana, 'k--', 'LineWidth', 1.4);
yline(E0, 'k--', 'LineWidth', 1.0);
grid on;
xlabel('time (s)');
ylabel('Total energy');
legend('位移约束 LCP', 'keff LCP', '解析分段解', '初始能量 E0', 'Location', 'best');
title(sprintf('总能量对比（碰后应不增, e = %.3f）', contact.e));


function [u_hist, v_hist, impact_times] = analytical_sdof_wall_piecewise( ...
    time, m, k, u0, v0, wall, restitution)
    % 无外力单自由度解析分段解：
    % m*u'' + k*u = 0, 约束 u <= wall, 碰撞律 v+ = -e*v-

    omega = sqrt(k/m);
    t_end = time(end);
    tol = 1e-12;

    u_hist = zeros(size(time));
    v_hist = zeros(size(time));
    impact_times = [];

    t0 = time(1);
    u_seg = u0;
    v_seg = v0;

    while t0 < t_end - tol
        tau_hit = next_hit_time(u_seg, v_seg, omega, wall, tol);

        if isinf(tau_hit) || (t0 + tau_hit > t_end)
            idx = find(time >= t0 - tol);
            tau = time(idx) - t0;
            [u_piece, v_piece] = free_response(u_seg, v_seg, omega, tau);
            u_hist(idx) = u_piece;
            v_hist(idx) = v_piece;
            break
        else
            t_hit = t0 + tau_hit;
            idx = find((time >= t0 - tol) & (time <= t_hit + tol));
            tau = time(idx) - t0;
            [u_piece, v_piece] = free_response(u_seg, v_seg, omega, tau);
            u_hist(idx) = u_piece;
            v_hist(idx) = v_piece;

            [~, v_minus] = free_response(u_seg, v_seg, omega, tau_hit);
            v_plus = -restitution * v_minus;

            impact_times(end+1) = t_hit; %#ok<AGROW>
            t0 = t_hit;
            u_seg = wall;
            v_seg = v_plus;

            if tau_hit < tol
                t0 = t0 + 10*tol;
            end
        end
    end
end


function tau_hit = next_hit_time(u0, v0, omega, wall, tol)
    % 在自由响应中求下一次满足 u=wall 且 v>0 的最小正时间
    a = u0;
    b = v0 / omega;
    R = hypot(a, b);

    if R < wall - tol
        tau_hit = inf;
        return
    end

    s = wall / R;
    if abs(s) > 1 + tol
        tau_hit = inf;
        return
    end
    s = max(-1.0, min(1.0, s));

    phi = atan2(a, b); % u = R*sin(omega*tau + phi)
    base = asin(s);
    targets = [base, pi-base];

    tau_hit = inf;
    for j = 1:2
        alpha = targets(j);
        n = ceil((phi + omega*tol - alpha) / (2*pi));
        tau = (alpha + 2*pi*n - phi) / omega;
        if tau <= tol
            tau = tau + 2*pi/omega;
        end

        [~, v_cand] = free_response(u0, v0, omega, tau);
        if (v_cand > tol) && (tau < tau_hit)
            tau_hit = tau;
        end
    end
end


function [u, v] = free_response(u0, v0, omega, tau)
    c = cos(omega*tau);
    s = sin(omega*tau);
    u = u0.*c + (v0/omega).*s;
    v = -u0*omega.*s + v0.*c;
end
