function [u_hist, v_hist, a_hist, time] = newmark_solver( ...
    M, K, F, dt, T, u0, v0, beta, gamma)
    % NEWMARK_SOLVER 使用 Newmark-β 方法求解线性动力学系统
    % 输入：质量矩阵 M，刚度矩阵 K，外力 F（函数句柄或向量/矩阵），
    % 时间步 dt，总时间 T，初始位移 u0，初始速度 v0，Newmark 参数 beta, gamma
    nd = length(u0);
    nt   = floor(T/dt);
    time = linspace(0, nt*dt, nt+1);
    u_hist = zeros(nd, nt+1);
    v_hist = zeros(nd, nt+1);
    a_hist = zeros(nd, nt+1);
    u = u0;
    v = v0;
    f0 = eval_force(F, 1, time);
    a = M \ (f0 - K*u);
    u_hist(:,1) = u;
    v_hist(:,1) = v;
    a_hist(:,1) = a;
    % 有效刚度矩阵 Keff = K + M/(beta*dt^2)
    Keff = K + M/(beta*dt^2);
    [L, U] = lu(Keff);
    for k = 1:nt
        f = eval_force(F, k+1, time);
        % 有效载荷 feff
        feff = f + M*( u/(beta*dt^2) + v/(beta*dt) + (1/(2*beta)-1)*a );
        u_new = U \ (L \ feff);
        a_new = (u_new - u)/(beta*dt^2) - v/(beta*dt) - (1/(2*beta)-1)*a;
        v_new = v + dt*((1-gamma)*a + gamma*a_new);
        u = u_new;
        v = v_new;
        a = a_new;
        u_hist(:,k+1) = u;
        v_hist(:,k+1) = v;
        a_hist(:,k+1) = a;
    end
end

function f = eval_force(F, k, time)
    % eval_force 处理不同格式的外力输入：函数句柄、向量或矩阵
    if isa(F,'function_handle')
        f = F(time(k));
    elseif isvector(F)
        f = F;
    elseif ismatrix(F)
        f = F(:,k);
    else
        error('Unsupported force format');
    end
end
