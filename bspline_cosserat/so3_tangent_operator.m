function T = so3_tangent_operator(phi)
% so3_tangent_operator 计算 SO(3) 上的右雅可比矩阵 (Tangent Operator T)
%
%   输入:
%       phi : 3x1 旋转向量
%
%   输出:
%       T   : 3x3 矩阵, 对应公式 (15) 中的 T(\tilde{\phi})

    % 1. 计算旋转向量的范数
    theta = norm(phi);

    % 2. 判断是否为小角度
    if theta < 1e-12
        % 当 ||phi|| 很小时，T 近似为单位阵
        T = eye(3);
    % elseif abs(theta)>pi && mod(abs(theta),2*pi) < 1e-2
    %     phi_hat = skew(phi);
    %     T = eye(3);
    else
        % 3. 计算所需的辅助量 alpha, beta
        alpha = sin(theta) / theta;
        beta  = (1 - cos(theta)) / (theta^2);

        % 4. 构造反对称矩阵 [phi]_x
        phi_hat = skew(phi);

        % 5. 根据公式 (15) 计算 T
        T = eye(3) ...
            - beta * phi_hat ...
            + ((1 - alpha) / (theta^2)) * (phi_hat^2);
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
