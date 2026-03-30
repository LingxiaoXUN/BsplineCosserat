function [dTc_dphi, dTTc_dphi] = so3_dTc_dphi(phi, c)
% so3_dTc_dphi  根据题目给出的公式，计算:
%       1)  ∂(T(phi)*c) / ∂phi
%       2)  ∂(T(phi)^T * c) / ∂phi
%
%   phi  : 3×1 旋转向量
%   c    : 3×1 向量
%
%   dTc_dphi   : 3×3 矩阵，对应 d/dphi [T(phi)*c]
%   dTTc_dphi  : 3×3 矩阵，对应 d/dphi [T(phi)^T * c]

    % 1) 计算 ||phi|| 并判断是否为小角度
    theta = norm(phi);
    eps_threshold = 1e-12;

    if theta < eps_threshold
        % 小角度近似
        % ∂(T c)/∂phi = 1/2 * ~c
        % ∂(T^T c)/∂phi = 1/2 * ~c
        half_c_hat  = 0.5 * skew(c);
        dTc_dphi    = half_c_hat;
        dTTc_dphi   = half_c_hat;
        return;
    end

    % 2) 若 theta 不太小, 则计算 alpha, beta
    alpha = sin(theta)/theta;
    beta  = (1 - cos(theta)) / (theta^2);

    % 3) 相关的反对称矩阵
    phi_hat = skew(phi);  % [phi]^
    c_hat   = skew(c);    % [c]^

    % 4) 计算 [phi, c]
    bracket_hat = c_hat*phi_hat-2*phi_hat*c_hat;          % 3×3

    % 5) 各项公用的标量 (phi' c)
    c_dot_phi = c * phi';  % 标量

    % 6) 逐项构造公式中的 3×3
    % -- 对应 ∂(T c)/∂phi --
    term1_tc = beta * c_hat;
    term2_tc = - ((alpha - 2 * beta)/(theta^2)) * (phi_hat * c_dot_phi);
    term3_tc = ((1 - alpha)/ (theta^2)) * bracket_hat;
    % phi_hat^2
    phi_hat_sq = phi_hat * phi_hat;
    term4_tc = ((beta * theta^2 + 3 * (alpha - 1)) / (theta^4)) *  phi_hat_sq * c_dot_phi;

    dTc_dphi = term1_tc + term2_tc + term3_tc + term4_tc;

    % -- 对应 ∂(T^T c)/∂phi --
    % 仅第一项系数与上面不同: beta/2
    dTTc_dphi = - term1_tc - term2_tc + term3_tc + term4_tc;
end
function S = skew(v)
% skew 将 3×1 向量 v 转化为 3×3 反对称矩阵:
%     [  0    -v3   v2
%       v3     0   -v1
%      -v2    v1    0  ]
    S = [   0     -v(3)   v(2);
          v(3)     0     -v(1);
         -v(2)   v(1)     0    ];
end