function dBTc_da = so3_dBTc_da(phi, c)
% so3_dBc_da 计算 ∂(B(phi)*c)/∂a，其中 a = [phi; p]
%
% B(phi) = [ T(phi)     0
%            0       R(phi)^T ]
% c = [c1; c2], 其中 c1, c2 ∈ R^3
%
% 返回 dBc_da ∈ R^(6×6)，其分块结构:
%   dBc_da = [ ∂(T c1)/∂phi     0
%              ∂(R^T c2)/∂phi   0 ]

    % 拆分 a 为 (c1, c2)
    c1 = c(1:3);
    c2 = c(4:6);

    c2_hat = skew(c2);

    R = expm(vector_tilde(phi));

    T = so3_tangent_operator(phi);

    dRc_dphi  = -R * c2_hat * T;      % ∂(R*c)/∂phi

    [~, dTTc_dphi] = so3_dTc_dphi(phi, c1);

    zero_3x3 = zeros(3,3);

    dBTc_da = [ dTTc_dphi, zero_3x3;
                dRc_dphi,      zero_3x3 ];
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
