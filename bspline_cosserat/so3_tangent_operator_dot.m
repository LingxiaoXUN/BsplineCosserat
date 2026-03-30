function Tdot = so3_tangent_operator_dot(phi, dotphi)
% so3_tangent_operator_dot 计算 T(phi) 的时间导数 \dot{T}(\phi)
%
% 根据以下公式：
%   若 ||phi|| ~= 0:
%       Tdot(phi) = - (beta/2)*dotPhi_hat
%                   - ((alpha - beta)*(phi'*dotphi)/||phi||^2) * phi_hat
%                   + ((1 - alpha)/||phi||^2) * [phi, dotphi]
%                   + ((beta*||phi||^2 + 6*(alpha - 1))*(phi'*dotphi)/(2*||phi||^4)) * (phi_hat^2)
%   否则:
%       Tdot(phi) = -(1/2) * dotPhi_hat
%
% 输入:
%   phi    : 3x1 旋转向量
%   dotphi : 3x1 旋转向量对时间的导数
%
% 输出:
%   Tdot   : 3x3 矩阵, 为 \dot{T}(\phi)

    % 1. 范数和内积
    theta     = norm(phi);          % ||phi||
    dot_phi_dot = phi' * dotphi;    % phi^T dotphi

    % 2. 反对称矩阵
    phi_hat    = skew(phi);         % [phi]^
    dotPhi_hat = skew(dotphi);      % [dotphi]^

    % 3. 判断是否小角度
    eps_threshold = 1e-12;  % 数值阈值，可根据需求调节
    if theta < eps_threshold
        % ||phi|| ~ 0 时
        Tdot = -0.5 * dotPhi_hat;
    else
        % 4. 计算 alpha, beta
        alpha = sin(theta) / theta;
        beta  = (1 - cos(theta)) / (theta^2);

        % 5. 计算 bracket [phi, dotphi] = [phi]^ dotphi + [dotphi]^ phi
        bracket_phi_dotphi = phi_hat*dotPhi_hat + dotPhi_hat*phi_hat;

        % 6. 计算各项
        term1 = - beta * dotPhi_hat;
        term2 = - ((alpha - 2 * beta) * (dot_phi_dot) / (theta^2)) * phi_hat;
        term3 =   ((1 - alpha) / (theta^2)) * bracket_phi_dotphi;

        % phi_hat^2
        phi_hat_sq = phi_hat * phi_hat;

        % 这项系数: (beta*||phi||^2 + 6*(alpha - 1)) / (2 * ||phi||^4)
        coeff_phi_hat_sq = (beta * (theta^2) + 3 * (alpha - 1)) / (theta^4);
        term4 = coeff_phi_hat_sq * (dot_phi_dot) * phi_hat_sq;

        % 7. 汇总
        Tdot = term1 + term2 + term3 + term4;
    end
end
function S = skew(v)
% skew 将 3x1 向量 v 转化为 3x3 反对称矩阵 [v]_x
%  [v]_x = [  0    -v3   v2
%             v3    0   -v1
%            -v2    v1   0  ]
    S = [     0    -v(3)   v(2);
           v(3)       0   -v(1);
          -v(2)    v(1)       0 ];
end