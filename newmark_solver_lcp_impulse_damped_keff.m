function [u_hist, v_hist, a_hist, time, contact_hist, gap_hist, lcp_info] = newmark_solver_lcp_impulse_damped_keff( ...
    M, Cd, K, F, dt, T, u0, v0, beta, gamma, contact)
% NEWMARK_SOLVER_LCP_IMPULSE_DAMPED_KEFF
% Newmark 预测 + 基于 Keff 的速度/位移耦合 LCP 接触求解器（含粘性阻尼）。
%
% 说明：
%   1) 本版本不使用 project_position。
%   2) 默认接触矩阵由 Keff 构造：A_gap = G*(Keff\B)，间隙互补 q = g_free（帆板/病态刚度路径）。
%   3) 若 contact.useVelocityImpulseLCP=true，则改用与 newmark_solver_lcp_impulse_damped 相同的速度级
%      冲量互补（A_imp = G*(Msolve\B)，q_v = G*v_free + e*(G*v)），便于单弹簧-刚性墙与解析解对齐；
%      默认 false，不改变现有帆板算例。
%   4) 默认对零质量自由度做极小正则；若 contact.skipMassRegularization=true 则 M 已含正则（CB 路径）。
%   5) LCP 正则比原版本更强，适合 mass_stiffness.mat 这类病态缩放矩阵。
%
% 模型：
%   M*a + Cd*v + K*u = f + B*lambda
%
% 这里将接触未知量 lambda 视为对有效刚度的修正量，随后映射到位移/速度/加速度修正。
%
% 输入：
%   M, Cd, K : 质量/阻尼/刚度矩阵，Cd 为空时按零阻尼处理
%   F        : 外力（函数句柄、向量或矩阵）
%   dt, T    : 步长与总时长
%   u0, v0   : 初始位移与速度
%   beta, gamma : Newmark 参数
%   contact  : 接触参数结构体
%
% contact 字段：
%   C              : (nc x nd) 间隙映射，g = C*u + gap
%   B (可选)       : (nd x nc) 力映射，默认 B = C'
%   gap (可选)     : 常量/向量/矩阵/函数句柄
%   z0 (可选)      : Lemke 初始向量
%   e (可选)       : 恢复系数，默认 0
%   theta (可选)   : 默认 1；间隙级 Keff-LCP 时缩放 du；useVelocityImpulseLCP 时缩放 u += theta*dt*dv
%   gapTol (可选)  : 激活阈值，默认 1e-10
%   continueOnFail : LCP 失败时是否继续（默认 false）
%   lcpRegScale    : LCP 正则缩放，默认 1e-8
%   skipMassRegularization : 为 true 时不再对传入 M 做正则（CB 的 Mr = T'*Msolve*T）
%   useVelocityImpulseLCP : 为 true 时启用速度级冲量 LCP（需配合 e；单自由度弹簧-墙演示用）

    if nargin < 11 || isempty(contact)
        error('newmark_solver_lcp_impulse_damped_keff:MissingContact', ...
            'contact is required for impulse LCP coupling.');
    end

    nd = length(u0);
    u0 = u0(:);
    v0 = v0(:);

    if isempty(Cd)
        Cd = zeros(nd, nd);
    end

    if ~isequal(size(M), [nd, nd]) || ~isequal(size(K), [nd, nd]) || ~isequal(size(Cd), [nd, nd])
        error('Matrix size mismatch: M, Cd, K must all be [%d, %d].', nd, nd);
    end

    % 质量阵用于 Keff 与 a = Msolve\(f-Ku-Cv)。全阶传入物理 M，在此做零质量正则。
    % CB 降阶传入的 Mr 已是 T'*regularize_mass_newmark(M_full)*T，须设 contact.skipMassRegularization=true，
    % 避免再次正则破坏 Keff_r = T'*Keff_full*T。
    if isfield(contact, 'skipMassRegularization') && logical(contact.skipMassRegularization)
        Msolve = M;
    else
        Msolve = regularize_mass_newmark(M);
    end

    nt = floor(T/dt);
    time = linspace(0, nt*dt, nt+1);

    u_hist = zeros(nd, nt+1);
    v_hist = zeros(nd, nt+1);
    a_hist = zeros(nd, nt+1);
    contact_hist = zeros(nd, nt+1);

    [G, B, z0_lcp, continue_on_fail, theta, gap_tol, use_vel_impulse_lcp, restitution] = ...
        parse_contact(contact, nd);
    nc = size(G, 1);

    inv_beta_dt2 = 1/(beta*dt^2);
    gamma_beta_dt = gamma/(beta*dt);

    Keff = K + gamma_beta_dt*Cd + inv_beta_dt2*Msolve;
    keff_perm = symamd(Keff);
    Keff_p = Keff(keff_perm, keff_perm);
    [R, chol_flag] = chol(Keff_p, 'lower');
    use_chol = (chol_flag == 0);
    if ~use_chol
        [L, U, p_lu, q_lu] = lu(Keff, 'vector');
    end

    % Keff-based contact matrix（间隙级 LCP）
    KeffInvB = solve_keff(B);
    A_gap = G * KeffInvB;

    % 速度级冲量 LCP（可选，与 newmark_solver_lcp_impulse_damped 同一 Msolve 映射）
    if use_vel_impulse_lcp
        MinvB = Msolve \ B;
        A_imp = G * MinvB;
    else
        MinvB = [];
        A_imp = [];
    end

    contact_reg_scale = 1e-8;
    if isfield(contact, 'lcpRegScale') && ~isempty(contact.lcpRegScale)
        contact_reg_scale = contact.lcpRegScale;
    end

    impulse_hist = zeros(nc, nt+1);
    gap_hist = zeros(nc, nt+1);
    lcp_info = struct('err', zeros(1, nt), 'iter', zeros(1, nt), ...
        'failed_step', 0, 'active', false(1, nt));

    u = u0;
    v = v0;
    f0 = eval_force(F, 1, time, nd);
    a = Msolve \ (f0 - Cd*v - K*u);

    u_hist(:,1) = u;
    v_hist(:,1) = v;
    a_hist(:,1) = a;
    gap_hist(:,1) = G*u + eval_gap(contact, 1, time, nc);

    for k = 1:nt
        f = eval_force(F, k+1, time, nd);

        % Newmark 自由预测（不含接触）
        u_pred = u + dt*v + dt^2*(0.5-beta)*a;
        v_pred = v + dt*(1-gamma)*a;

        rhs_free = f + Msolve*(inv_beta_dt2*u_pred) + Cd*(gamma_beta_dt*u_pred - v_pred);
        u_free = solve_keff(rhs_free);
        a_free = inv_beta_dt2*(u_free - u_pred);
        v_free = v_pred + gamma*dt*a_free;

        g_free = G*u_free + eval_gap(contact, k+1, time, nc);

        lambda = zeros(nc,1);
        lcp_err = 0;
        lcp_iter = -1;

        if use_vel_impulse_lcp
            % 速度级冲量互补（Newton 恢复系数 e 经 q_v 进入 LCP）
            vn_free = G * v_free;
            activate_vel = (g_free <= gap_tol) & (vn_free < 0);
            if any(activate_vel)
                act_idx = find(activate_vel);
                q_v = G*v_free + restitution*(G*v);
                q_act = q_v(act_idx);
                if isempty(z0_lcp)
                    z0_act = [];
                else
                    z0_act = z0_lcp(act_idx);
                end

                A_act = A_imp(act_idx, act_idx);
                reg = 1e-12 * max(1, norm(A_act, 'fro'));
                A_act = A_act + reg * speye(length(act_idx));

                [impulse_act, lcp_err, lcp_iter] = lemke(A_act, q_act, z0_act);
                lambda = zeros(nc,1);
                lambda(act_idx) = impulse_act;
                lcp_info.active(k) = true;

                if lcp_err ~= 0
                    if continue_on_fail
                        lambda = zeros(nc,1);
                        if lcp_info.failed_step == 0
                            lcp_info.failed_step = k;
                        end
                    else
                        error('newmark_solver_lcp_impulse_damped_keff:LCPFailure', ...
                            'Velocity impulse LCP failed at step %d (err=%d, iter=%d).', ...
                            k, lcp_err, lcp_iter);
                    end
                end
            end

            z0_lcp = lambda;

            dv_imp = MinvB * lambda;
            v_new = v_free + dv_imp;
            u_new = u_free + theta*dt*dv_imp;
            a_new = Msolve \ (f - Cd*v_new - K*u_new);
        else
            % 间隙级 Keff-LCP：预测步触碰/穿透即激活
            activate = (g_free <= gap_tol);
            if any(activate)
                act_idx = find(activate);
                q_act = g_free(act_idx);
                if isempty(z0_lcp)
                    z0_act = [];
                else
                    z0_act = z0_lcp(act_idx);
                end

                A_act = A_gap(act_idx, act_idx);
                reg = contact_reg_scale * max(1, norm(A_act, 'fro'));
                A_act = A_act + reg * speye(length(act_idx));

                [lambda_act, lcp_err, lcp_iter] = lemke(A_act, q_act, z0_act);
                lambda = zeros(nc,1);
                lambda(act_idx) = lambda_act;
                lcp_info.active(k) = true;

                if lcp_err ~= 0
                    if continue_on_fail
                        lambda = zeros(nc,1);
                        if lcp_info.failed_step == 0
                            lcp_info.failed_step = k;
                        end
                    else
                        error('newmark_solver_lcp_impulse_damped_keff:LCPFailure', ...
                            'Keff-based LCP failed at step %d (err=%d, iter=%d).', ...
                            k, lcp_err, lcp_iter);
                    end
                end
            end

            z0_lcp = lambda;

            du = solve_keff(B * lambda);
            du_corr = theta * du;
            u_new = u_free + du_corr;
            v_new = v_free + gamma_beta_dt * du_corr;
            a_new = a_free + inv_beta_dt2 * du_corr;
        end

        % 末步非穿透夹紧：若数值误差或接触集漏判导致仍有穿墙，
        % 继续在接触法向上做小幅修正，直到步末间隙非负。
        [u_new, v_new, a_new] = enforce_nonpenetration(u_new, v_new, a_new, k+1, time, nc, G, gap_tol);

        u = u_new;
        v = v_new;
        a = a_new;

        u_hist(:,k+1) = u;
        v_hist(:,k+1) = v;
        a_hist(:,k+1) = a;
        impulse_hist(:,k+1) = lambda;
        gap_hist(:,k+1) = G*u + eval_gap(contact, k+1, time, nc);
        contact_hist(:,k+1) = B * lambda;
        lcp_info.err(k) = lcp_err;
        lcp_info.iter(k) = lcp_iter;
    end

    function x = solve_keff(rhs)
        if isvector(rhs)
            rhs = rhs(:);
            if use_chol
                rhs_p = rhs(keff_perm);
                y = R \ rhs_p;
                x_p = R' \ y;
                x = zeros(nd,1);
                x(keff_perm) = x_p;
            else
                x = zeros(nd,1);
                x(q_lu) = U \ (L \ rhs(p_lu));
            end
            return;
        end

        nrhs = size(rhs, 2);
        x = zeros(nd, nrhs);
        if use_chol
            rhs_p = rhs(keff_perm, :);
            y = R \ rhs_p;
            x_p = R' \ y;
            x(keff_perm, :) = x_p;
        else
            x(q_lu, :) = U \ (L \ rhs(p_lu, :));
        end
    end

    function [u_fix, v_fix, a_fix] = enforce_nonpenetration(u_in, v_in, a_in, step_idx, time_vec, nc_local, G_local, gap_tol_local)
        u_fix = u_in;
        v_fix = v_in;
        a_fix = a_in;
        max_proj_iter = 5;

        for proj_k = 1:max_proj_iter
            g_now = G_local * u_fix + eval_gap(contact, step_idx, time_vec, nc_local);
            viol = find(g_now < -gap_tol_local);
            if isempty(viol)
                return;
            end

            % Keff 加权穿透修正，与 LCP 中 A = G*(Keff\B) 同一算子结构；避免欧氏 G'* (G*G')^{-1}
            % 在降阶 q 空间与全阶 u 空间几何不一致导致接触段大幅分叉。
            Gviol = G_local(viol, :);
            W = Gviol * solve_keff(Gviol.');
            reg = max(1e-12 * max(1, norm(W, 'fro')), eps(max(1, norm(W, 'fro'))));
            alpha = (W + reg * speye(length(viol))) \ (-g_now(viol));
            dq = solve_keff(Gviol.' * alpha);

            u_fix = u_fix + dq;
            v_fix = v_fix + gamma_beta_dt * dq;
            a_fix = a_fix + inv_beta_dt2 * dq;
        end
    end
end

function f = eval_force(F, k, time, nd)
    if isa(F,'function_handle')
        f = F(time(k));
    elseif isvector(F)
        f = F;
    elseif ismatrix(F)
        f = F(:,k);
    else
        error('Unsupported force format');
    end

    f = f(:);
    if length(f) ~= nd
        error('Force dimension mismatch: expected %d, got %d.', nd, length(f));
    end
end

function g = eval_gap(contact, k, time, nc)
    if ~isfield(contact, 'gap') || isempty(contact.gap)
        g = zeros(nc,1);
        return
    end

    gap = contact.gap;
    if isa(gap, 'function_handle')
        g = gap(time(k));
    elseif isvector(gap)
        if length(gap) == nc
            g = gap;
        elseif nc == 1 && length(gap) >= k
            g = gap(k);
        else
            error('Invalid vector gap size.');
        end
    elseif ismatrix(gap)
        if size(gap,1) ~= nc || size(gap,2) < k
            error('Invalid matrix gap size.');
        end
        g = gap(:,k);
    else
        error('Unsupported gap format.');
    end

    g = g(:);
    if length(g) ~= nc
        error('Gap dimension mismatch: expected %d, got %d.', nc, length(g));
    end
end

function [G, B, z0_lcp, continue_on_fail, theta, gap_tol, use_vel_impulse_lcp, restitution] = ...
        parse_contact(contact, nd)
    if ~isstruct(contact) || ~isfield(contact, 'C')
        error('contact must be a struct and contain field C.');
    end

    G = contact.C;
    if size(G,2) ~= nd
        error('C size mismatch: expected second dimension %d.', nd);
    end

    nc = size(G,1);

    if isfield(contact, 'B') && ~isempty(contact.B)
        B = contact.B;
    else
        B = G';
    end
    if ~isequal(size(B), [nd, nc])
        error('B size mismatch: expected [%d, %d].', nd, nc);
    end

    if isfield(contact, 'z0') && ~isempty(contact.z0)
        z0_lcp = contact.z0(:);
        if length(z0_lcp) ~= nc
            error('z0 length mismatch: expected %d.', nc);
        end
    else
        z0_lcp = [];
    end

    continue_on_fail = false;
    if isfield(contact, 'continueOnFail')
        continue_on_fail = logical(contact.continueOnFail);
    end

    theta = 1.0;
    if isfield(contact, 'theta') && ~isempty(contact.theta)
        theta = contact.theta;
    end

    gap_tol = 1e-10;
    if isfield(contact, 'gapTol') && ~isempty(contact.gapTol)
        gap_tol = contact.gapTol;
    end

    use_vel_impulse_lcp = false;
    if isfield(contact, 'useVelocityImpulseLCP') && ~isempty(contact.useVelocityImpulseLCP)
        use_vel_impulse_lcp = logical(contact.useVelocityImpulseLCP);
    end

    restitution = 0.0;
    if isfield(contact, 'e') && ~isempty(contact.e)
        restitution = contact.e;
    end
    restitution = min(max(restitution, 0.0), 1.0);

end