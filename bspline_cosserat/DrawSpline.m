function DrawSpline(n, k, P, NodeVector)
% B样条的绘图函数
% 已知n+1个控制顶点P(i), k次B样条，P是3*(n+1)矩阵存控制顶点坐标, 节点向量NodeVector
plot3(P(1, 1:n+1), P(2, 1:n+1), P(3, 1:n+1),...
                    'o','LineWidth',1,...
                    'MarkerEdgeColor','k',...
                    'MarkerFaceColor','g',...
                    'MarkerSize',9);
line(P(1, 1:n+1), P(2, 1:n+1), P(3, 1:n+1));
Nik = zeros(n+1, 1);
for u = 0 : 0.02 : 1
    for i = 0 : 1 : n
        Nik(i+1, 1) = BaseFunction(i, k , u, NodeVector);
    end
    p_u = P * Nik;
    if u == 0
        tempx = p_u(1,1);
        tempy = p_u(2,1);
        tempz = p_u(3,1);
        line([tempx p_u(1,1)], [tempy p_u(2,1)], [tempz p_u(3,1)],...
            'Marker','o','LineStyle','-', 'Color',[.3 .6 .9], 'LineWidth',2);
    else
        line([tempx p_u(1,1)], [tempy p_u(2,1)], [tempz p_u(3,1)],...
            'Marker','o','LineStyle','-', 'Color',[.3 .6 .9], 'LineWidth',2);
        tempx = p_u(1,1);
        tempy = p_u(2,1);
        tempz = p_u(3,1);
    end
end
