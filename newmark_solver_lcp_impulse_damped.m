function [u_hist, v_hist, a_hist, time, impulse_hist, gap_hist, lcp_info] = newmark_solver_lcp_impulse_damped( ...
    M, Cd, K, F, dt, T, u0, v0, beta, gamma, contact)
% NEWMARK_SOLVER_LCP_IMPULSE_DAMPED
% Newmark 预测 + 速度级 LCP（冲量变量）接触求解器（含粘性阻尼）。
%
% 模型：
%   M*a + Cd*v + K*u = f + B*pulse/dt (冲量通过速度修正处理)
%
% 速度级 LCP：
%   A*p + q_v >= 0, p >= 0, p'*(A*p + q_v) = 0
% 其中：
%   A   = G*(M\B)
%   q_v = G*v_free + e*(G*v_k)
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
%   B (可选)       : (nd x nc) 冲量映射，默认 B = C'
%   gap (可选)     : 常量/向量/矩阵/函数句柄
%   z0 (可选)      : Lemke 初始向量
%   e (可选)       : 恢复系数，默认 0
%   theta (可选)   : 位移修正系数，默认 0（冲量只修正速度）
%   gapTol (可选)  : 激活阈值，默认 1e-10
%   projectPosition: 是否投影回非穿透域，默认 true
%   continueOnFail : LCP 失败时是否继续（默认 false）

    if nargin < 11 || isempty(contact)
        error('newmark_solver_lcp_impulse_damped:MissingContact', ...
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

    nt = floor(T/dt);
    time = linspace(0, nt*dt, nt+1);

    u_hist = zeros(nd, nt+1);
    v_hist = zeros(nd, nt+1);
    a_hist = zeros(nd, nt+1);

    [G, B, z0_lcp, continue_on_fail, restitution, theta, gap_tol, project_position] = parse_contact(contact, nd);
    nc = size(G, 1);

    MinvB = M \ B;
    A = G * MinvB;

    inv_beta_dt2 = 1/(beta*dt^2);
    gamma_beta_dt = gamma/(beta*dt);

    Keff = K + gamma_beta_dt*Cd + inv_beta_dt2*M;
    [L, U] = lu(Keff);

    impulse_hist = zeros(nc, nt+1);
    gap_hist = zeros(nc, nt+1);
    lcp_info = struct('err', zeros(1, nt), 'iter', zeros(1, nt), ...
        'failed_step', 0, 'active', false(1, nt));

    u = u0;
    v = v0;
    f0 = eval_force(F, 1, time, nd);
    a = M \ (f0 - Cd*v - K*u);

    u_hist(:,1) = u;
    v_hist(:,1) = v;
    a_hist(:,1) = a;
    gap_hist(:,1) = G*u + eval_gap(contact, 1, time, nc);

    for k = 1:nt
        f = eval_force(F, k+1, time, nd);

        % Newmark 自由预测（不含接触冲量）
        u_pred = u + dt*v + dt^2*(0.5-beta)*a;
        v_pred = v + dt*(1-gamma)*a;

        rhs_free = f + M*(inv_beta_dt2*u_pred) + Cd*(gamma_beta_dt*u_pred - v_pred);
        u_free = U \ (L \ rhs_free);
        a_free = inv_beta_dt2*(u_free - u_pred);
        v_free = v_pred + gamma*dt*a_free;

        g_free = G*u_free + eval_gap(contact, k+1, time, nc);

        impulse = zeros(nc,1);
        lcp_err = 0;
        lcp_iter = -1;

        % 仅在预测步触碰/穿透且法向相对速度为闭合时激活冲量 LCP
        vn_free = G*v_free;
        activate = (g_free <= gap_tol) & (vn_free < 0);
        if any(activate)
            act_idx = find(activate);
            q_v = G*v_free + restitution*(G*v);

            A_act = A(act_idx, act_idx);
            q_act = q_v(act_idx);

            if isempty(z0_lcp)
                z0_act = [];
            else
                z0_act = z0_lcp(act_idx);
            end

            % 退化情况下给一个很小的对角正则，避免奇异导致射线终止
            reg = 1e-12 * max(1, norm(A_act, 'fro'));
            A_act = A_act + reg * speye(length(act_idx));

            [impulse_act, lcp_err, lcp_iter] = lemke(A_act, q_act, z0_act);
            impulse = zeros(nc,1);
            impulse(act_idx) = impulse_act;
            lcp_info.active(k) = true;

            if lcp_err ~= 0
                if continue_on_fail
                    impulse = zeros(nc,1);
                    if lcp_info.failed_step == 0
                        lcp_info.failed_step = k;
                    end
                else
                    error('newmark_solver_lcp_impulse_damped:LCPFailure', ...
                        'Impulse LCP failed at step %d (err=%d, iter=%d).', ...
                        k, lcp_err, lcp_iter);
                end
            end
        end

        z0_lcp = impulse;

        % 冲量修正
        dv_imp = MinvB * impulse;
        v_new = v_free + dv_imp;
        u_new = u_free + theta*dt*dv_imp;

        if project_position
            g_new = G*u_new + eval_gap(contact, k+1, time, nc);
            neg = find(g_new < 0);
            if ~isempty(neg)
                Gneg = G(neg,:);
                gneg = g_new(neg);
                du = Gneg' * ((Gneg*Gneg') \ (-gneg));
                u_new = u_new + du;
            end
        end

        % 冲量是瞬时作用，不按整步等效接触力持续施加
        a_new = M \ (f - Cd*v_new - K*u_new);

        u = u_new;
        v = v_new;
        a = a_new;

        u_hist(:,k+1) = u;
        v_hist(:,k+1) = v;
        a_hist(:,k+1) = a;
        impulse_hist(:,k+1) = impulse;
        gap_hist(:,k+1) = G*u + eval_gap(contact, k+1, time, nc);
        lcp_info.err(k) = lcp_err;
        lcp_info.iter(k) = lcp_iter;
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

function [G, B, z0_lcp, continue_on_fail, restitution, theta, gap_tol, project_position] = parse_contact(contact, nd)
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

    restitution = 0.0;
    if isfield(contact, 'e') && ~isempty(contact.e)
        restitution = contact.e;
    end
    restitution = min(max(restitution, 0.0), 1.0);

    theta = 0.0;
    if isfield(contact, 'theta') && ~isempty(contact.theta)
        theta = contact.theta;
    end

    gap_tol = 1e-10;
    if isfield(contact, 'gapTol') && ~isempty(contact.gapTol)
        gap_tol = contact.gapTol;
    end

    project_position = true;
    if isfield(contact, 'projectPosition') && ~isempty(contact.projectPosition)
        project_position = logical(contact.projectPosition);
    end
end
