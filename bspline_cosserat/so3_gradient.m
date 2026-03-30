function [dRc_dphi, dRtc_dphi] = so3_gradient(c, R, T)
% so3_gradient 计算题目中给出的两个梯度:
%   1) d(R*c)/d(phi)
%   2) d(R^T*c)/d(phi)
%
% 输入:
%   phi : 3x1 旋转向量
%   c   : 3x1 向量
%
% 输出:
%   dRc_dphi  : 3x3 矩阵, 其第 i 列为 (R*c) 对 phi_i 的偏导数
%   dRtc_dphi : 3x3 矩阵, 其第 i 列为 (R^T*c) 对 phi_i 的偏导数

    % % 1. 计算旋转矩阵 R = exp(phi^)
    % R = so3_exp(phi);
    % 
    % % 2. 计算切向算子 T(phi)
    % T = so3_tangent_operator(phi);

    % 3. 构造反对称矩阵 [c]_x
    c_hat = skew(c);

    % 4. 根据公式计算梯度
    dRc_dphi  = -R * c_hat * T;      % ∂(R*c)/∂phi
    dRtc_dphi =  R' * c_hat * R * T; % ∂(R^T*c)/∂phi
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
