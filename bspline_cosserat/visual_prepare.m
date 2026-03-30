scrsz             = get(0,'ScreenSize');

fig = figure('color','w','Position',[scrsz(3)/24 2*scrsz(4)/48 11*scrsz(3)/12 9*scrsz(4)/10]);
% hold on
xlabel('X [cm]')
ylabel('Y [cm]')
zlabel('Z [cm]')
view(0,0);
axis equal
material dull;   % 设置材质为光亮
light('Position', [100 -100 100]);            % 添加一个光源
lighting gouraud; % 设置光照模型为Gouraud光照，以平滑渲染