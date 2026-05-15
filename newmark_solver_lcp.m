function [u_hist, v_hist, a_hist, time, lambda_hist, gap_hist, lcp_info] = newmarksolverlcp( ...
    M, K, F, dt, T, u0, v0, beta, gamma, contact)
% NEWMARKSOLVERLCP 使用 Newmark-β + Lemke 求解带互补约束的动力学问题。
%
% 调用方式：
%   [u_hist,v_hist,a_hist,time,lambda_hist,gap_hist,lcp_info] = ...
%       newmarksolverlcp(M,K,F,dt,T,u0,v0,beta,gamma,contact)
%
% LCP 形式：
%   W*lambda + q >= 0,
%   lambda >= 0,
%   lambda'*(W*lambda + q) = 0.
%
% contact 结构体字段：
%   C              : (nc x nd) 间隙映射，g = C*u + gap
%   B (可选)       : (nd x nc) 接触力映射，默认 B = C'
%   gap (可选)     : 常量/向量/矩阵/函数句柄，表示 g 的偏置项
%   z0 (可选)      : Lemke 初始基向量
%   continueOnFail : LCP 失败时是否继续（默认 false）

    if nargin < 10 || isempty(contact)
        error('newmarksolverlcp:MissingContact', ...
            'contact is required for LCP coupling.');
    end

    nd = length(u0);
    u0 = u0(:);
    v0 = v0(:);
    nt = floor(T/dt);
    time = linspace(0, nt*dt, nt+1);

    u_hist = zeros(nd, nt+1);
    v_hist = zeros(nd, nt+1);
    a_hist = zeros(nd, nt+1);

    [C, B, z0_lcp, continue_on_fail] = parse_contact(contact, nd);
    nc = size(C, 1);

    Keff = K + M/(beta*dt^2);
    [L, U] = lu(Keff);
    Keff_inv_B = U \ (L \ B);
    W = C * Keff_inv_B;

    lambda_hist = zeros(nc, nt+1);
    gap_hist = zeros(nc, nt+1);
    lcp_info = struct('err', zeros(1, nt), 'iter', zeros(1, nt), 'failed_step', 0);

    u = u0;
    v = v0;
    f0 = eval_force(F, 1, time, nd);
    lambda0 = lambda_hist(:,1);
    a = M \ (f0 - K*u + B*lambda0);

    u_hist(:,1) = u;
    v_hist(:,1) = v;
    a_hist(:,1) = a;
    gap_hist(:,1) = C*u + eval_gap(contact, 1, time, nc);

    inv_beta_dt2 = 1/(beta*dt^2);

    for k = 1:nt
        f = eval_force(F, k+1, time, nd);

        u_pred = u + dt*v + dt^2*(0.5-beta)*a;
        v_pred = v + dt*(1-gamma)*a;

        rhs_free = f + M*(inv_beta_dt2*u_pred);
        u_free = U \ (L \ rhs_free);

        q_lcp = C*u_free + eval_gap(contact, k+1, time, nc);
        [lambda, lcp_err, lcp_iter] = lemke(W, q_lcp, z0_lcp);

        if lcp_err ~= 0
            if continue_on_fail
                lambda = zeros(nc,1);
                if lcp_info.failed_step == 0
                    lcp_info.failed_step = k;
                end
            else
                error('newmarksolverlcp:LCPFailure', ...
                    'LCP failed at step %d (err=%d, iter=%d).', k, lcp_err, lcp_iter);
            end
        end

        z0_lcp = lambda;
        u_new = u_free + Keff_inv_B*lambda;
        a_new = inv_beta_dt2*(u_new - u_pred);
        v_new = v_pred + gamma*dt*a_new;

        u = u_new;
        v = v_new;
        a = a_new;

        u_hist(:,k+1) = u;
        v_hist(:,k+1) = v;
        a_hist(:,k+1) = a;
        lambda_hist(:,k+1) = lambda;
        gap_hist(:,k+1) = C*u + eval_gap(contact, k+1, time, nc);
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

function [C, B, z0_lcp, continue_on_fail] = parse_contact(contact, nd)
    if ~isstruct(contact) || ~isfield(contact, 'C')
        error('contact must be a struct and contain field C.');
    end

    C = contact.C;
    if size(C,2) ~= nd
        error('C size mismatch: expected second dimension %d.', nd);
    end

    nc = size(C,1);

    if isfield(contact, 'B') && ~isempty(contact.B)
        B = contact.B;
    else
        B = C';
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
end
