function [u_hist, v_hist, a_hist, time, impulse_hist, gap_hist, lcp_info, cb_info] = ...
    newmark_solver_lcp_impulse_damped_cb_keff( ...
    M, C, K, F, dt, T, u0, v0, beta, gamma, contact, boundary_dofs, k)
% NEWMARK_SOLVER_LCP_IMPULSE_DAMPED_CB_KEFF
% Craig-Bampton (CB) + Keff-based Newmark/LCP coupling solver with damping.
%
% Compared with the original CB solver:
%   1) project_position is not used.
%   2) The contact operator is built through the reduced Keff system, not M.
%   3) The reduced contact solve uses the stronger Keff-based regularization.

    nd = length(u0);
    u0 = u0(:);
    v0 = v0(:);
    nt = floor(T/dt);

    if ~isequal(size(M), [nd, nd]) || ~isequal(size(K), [nd, nd]) || ~isequal(size(C), [nd, nd])
        error('Size mismatch: M, K, C must all be [%d, %d].', nd, nd);
    end

    if isempty(boundary_dofs)
        error('boundary_dofs cannot be empty.');
    end

    boundary_dofs = unique(boundary_dofs(:), 'stable');
    if any(boundary_dofs < 1) || any(boundary_dofs > nd)
        error('boundary_dofs contains invalid indices.');
    end

    internal_dofs = setdiff((1:nd)', boundary_dofs, 'stable');
    ni = length(internal_dofs);
    nb = length(boundary_dofs);

    if ni == 0
        k_eff = 0;
    else
        k_eff = min(max(round(k), 0), ni);
    end

    perm = [internal_dofs; boundary_dofs];

    Mii = M(internal_dofs, internal_dofs);
    Kii = K(internal_dofs, internal_dofs);
    Kib = K(internal_dofs, boundary_dofs);

    if ni > 0
        Psi_ic = -(Kii \ Kib);
    else
        Psi_ic = zeros(0, nb);
    end

    [Phi_ik, omega2_keep] = fixed_interface_modes(Kii, Mii, k_eff);

    T_w = [Psi_ic, Phi_ik; speye(nb), sparse(nb, k_eff)];
    nr = nb + k_eff;

    T_cb = sparse(nd, nr);
    T_cb(perm, :) = T_w;

    % 须与全阶 newmark_solver_lcp_impulse_damped_keff 使用同一 Msolve：
    % Keff_full = K + γ/(βdt)Cd + 1/(βdt^2)*Msolve  =>  Keff_r = T'*Keff_full*T
    % 若用 Mr=T'*M*T 再在降阶维上单独正则，一般 T'*Keff_full*T ≠ Keff(Mr)，接触 LCP 与全阶不对齐。
    Msolve_full = regularize_mass_newmark(M);
    Mr = T_cb' * Msolve_full * T_cb;
    Kr = T_cb' * K * T_cb;
    Cr = T_cb' * C * T_cb;

    q0 = project_to_reduced(Msolve_full, T_cb, u0);
    qv0 = project_to_reduced(Msolve_full, T_cb, v0);

    contact_r = reduce_contact(contact, T_cb, nd);
    % 见 newmark_solver_lcp_impulse_damped_keff：勿对 Mr 二次正则
    contact_r.skipMassRegularization = true;
    Fr = make_reduced_force(F, T_cb, nd, dt, nt);

    [q_hist, qv_hist, qa_hist, time, impulse_hist, gap_hist, lcp_info] = ...
        newmark_solver_lcp_impulse_damped_keff( ...
        Mr, Cr, Kr, Fr, dt, T, q0, qv0, beta, gamma, contact_r);

    u_hist = full(T_cb * q_hist);
    v_hist = full(T_cb * qv_hist);
    a_hist = full(T_cb * qa_hist);

    cb_info = struct();
    cb_info.boundary_dofs = boundary_dofs;
    cb_info.internal_dofs = internal_dofs;
    cb_info.k_requested = k;
    cb_info.k_used = k_eff;
    cb_info.permutation = perm;
    cb_info.T_cb = T_cb;
    cb_info.Psi_ic = Psi_ic;
    cb_info.Phi_ik = Phi_ik;
    cb_info.omega2_keep = omega2_keep;
    cb_info.Mr = Mr;
    cb_info.Kr = Kr;
    cb_info.Cr = Cr;
end

function Fr = make_reduced_force(F, T_cb, nd, dt, nt)
    if isa(F, 'function_handle')
        Fr = @(t) T_cb' * force_from_handle(F, t, nd);
    elseif isvector(F)
        fv = F(:);
        if length(fv) ~= nd
            error('Force dimension mismatch: expected %d, got %d.', nd, length(fv));
        end
        fr_const = T_cb' * fv;
        Fr = @(~) fr_const;
    elseif ismatrix(F)
        if size(F,1) ~= nd
            error('Matrix force first dimension mismatch: expected %d, got %d.', nd, size(F,1));
        end
        if size(F,2) < nt+1
            error('Matrix force second dimension mismatch: expected at least %d columns.', nt+1);
        end
        Fr = @(t) T_cb' * F(:, min(max(round(t/dt)+1, 1), size(F,2)));
    else
        error('Unsupported force format.');
    end
end

function x = force_from_handle(Fh, t, nd)
    x = Fh(t);
    x = x(:);
    if length(x) ~= nd
        error('Force dimension mismatch: expected %d, got %d.', nd, length(x));
    end
end

function qr = project_to_reduced(M, T, x)
    A = T' * M * T;
    b = T' * M * x;
    qr = A \ b;
end

function contact_r = reduce_contact(contact, T_cb, nd)
    if ~isstruct(contact) || ~isfield(contact, 'C')
        error('contact must be a struct and contain field C.');
    end

    Cc = contact.C;
    if size(Cc,2) ~= nd
        error('contact.C size mismatch: expected second dimension %d.', nd);
    end

    contact_r = contact;
    contact_r.C = Cc * T_cb;

    nc = size(Cc,1);
    if isfield(contact, 'B') && ~isempty(contact.B)
        Bc = contact.B;
        if ~isequal(size(Bc), [nd, nc])
            error('contact.B size mismatch: expected [%d, %d].', nd, nc);
        end
    else
        Bc = Cc';
    end

    contact_r.B = T_cb' * Bc;
end

function [Phi, omega2] = fixed_interface_modes(Kii, Mii, k)
    ni = size(Kii, 1);
    if ni == 0 || k == 0
        Phi = zeros(ni, 0);
        omega2 = zeros(0, 1);
        return
    end

    try
        [V, D] = eigs(Kii, Mii, k, 'sm');
        lam = real(diag(D));
    catch
        [Vall, Dall] = eig(full(Kii), full(Mii));
        lam_all = real(diag(Dall));
        [~, idx] = sort(lam_all, 'ascend');
        idx = idx(1:k);
        V = Vall(:, idx);
        lam = lam_all(idx);
    end

    [omega2, order] = sort(lam, 'ascend');
    V = V(:, order);

    Phi = zeros(size(V));
    for i = 1:size(V,2)
        vi = V(:,i);
        nrm = sqrt(real(vi' * (Mii * vi)));
        if nrm < 1e-14
            Phi(:,i) = vi;
        else
            Phi(:,i) = vi / nrm;
        end
    end
end