data2 = [3:30; 2*ones(1,28); norm_pp2];
data3 = [4:30; 3*ones(1,27); norm_pp3];
data4 = [5:30; 4*ones(1,26); norm_pp4];
data5 = [6:30; 5*ones(1,25); norm_pp5];

% data2 = data2(:,6:20);
% data3 = data3(:,6:20);
% data4 = data4(:,6:20);
% data5 = data5(:,6:20);

X = [data2(1,:), data3(1,:), data4(1,:), data5(1,:)];
Y = [data2(2,:), data3(2,:), data4(2,:), data5(2,:)];
Z = [data2(3,:), data3(3,:), data4(3,:), data5(3,:)];

% 三维散点可视化（先看分布）
figure;
scatter3(X, Y, Z, 36, Z, 'filled'); colorbar
title('3D scatter colored by Z');

% 拟合曲面 (用griddata插值)
xi = linspace(min(X), max(X), 50);
yi = linspace(min(Y), max(Y), 50);
[XI, YI] = meshgrid(xi, yi);
ZI = griddata(X, Y, Z, XI, YI, 'cubic');

% 绘制三维曲面
figure;
surf(XI, YI, ZI, ZI, 'EdgeColor','none'); % 根据Z值着色
colorbar
xlabel('X'); ylabel('Y'); zlabel('Z');
title('3D surface colored by Z');
view(3)