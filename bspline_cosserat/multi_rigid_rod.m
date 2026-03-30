close all

% 设定保存图像的文件夹
% outputFolder = 'D:\Post-doc\workspace\bspline_cosserat\video\frames2';
% if ~exist(outputFolder, 'dir')
%     mkdir(outputFolder);
% end

% Material.E = 200e3; 
% Material.mu = 10;                            %  Shear viscosity modulus
% Material.Poi = 0.45;                              % [-]    Poisson
% Material.ro = 2000;                           % [kg/m^3]
% Material.color = 'b';    
% Length = 0.5;
% Radius = [0.02 0.01];  
% Baseframevector = [0;0*-pi/2;0;0;0;0];
% Num_element = 10;
% Num_int = 100;
% NurbsSetting = [3,2,6];

Rod1 = CreateRod('softrod');
Rod1.Material.color = 'r';
Rod1.Material.E = 1000e3;
Rod1.Material.ro = 1000;
Rod1.Material.mu = 0;
Rod1.Baseframevector = [0;0;0;0;0;0];
Rod1.Length = 0.5;
Rod1.Radius = [0.05 0.05]; 
Rod1.Num_int = 25;
Rod1 = Updatepara(Rod1);


Rod2 = CreateRod('rigidrod');
Rod2.Material.color = 'b';
Rod2.Material.ro = 1000;
Rod2.Material.mu = 0;
Rod2.Baseframevector = [0;-pi/2;0;0.5;0;0];
Rod2.Length = 0.5;
Rod2.Radius = [0.05 0.05]; 
Rod2 = Updatepara(Rod2);

Rod3 = CreateRod('softrod');
Rod3.Material.mu = 0;
Rod3.Material.ro = 1000;
Rod3.Material.E = 1000e3; 
Rod3.Material.color = 'g';
Rod3.Baseframevector = [0;-pi/2;0;0.5;0;0.5];
Rod3.Length = 0.5;
Rod3.Radius = [0.05 0.05];
Rod3.Num_int = 25;
Rod3 = Updatepara(Rod3);

%%Create scene
Scene = CreateScene();

%%Add objects
Scene = Scene.AddObject(Rod1);
Scene = Scene.AddObject(Rod2);
Scene = Scene.AddObject(Rod3);

%%Display topology
Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);

%%Add boundary conditions
Baseframevector = [0;0;0;0;0;0];
index = 1; target = Baseframevector; mode = [0;0;0;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

index1 = 26; index2 = 27; mode = [0;0;0;1;1;1];
gr = eye(4);
Scene = Scene.AddConnection([index1;index2], gr, mode);

index1 = 28; index2 = 29; mode = [0;0;0;1;1;1];
gr = eye(4);
Scene = Scene.AddConnection([index1;index2], gr, mode);

%%Initial scene
for i = 1:10
    Solver = StaticSolver(Scene);
    Scene = Solver.NewtonRaphson();
end
Scene = Scene.DisplayScene();

t = 0; tend = 5; dt = 0.01;
i = 0;
k = 10;
energy = 0;
Scene.Gra = [0;0;0;0;0;-0.2*9.80];
while t<tend
    i = i+1;
    %%Add boundary conditions
    % if t>0.5
    %     %%Add external forces
    %     index = 101; Force = [0;0;0;0;0;0];
    %     Scene = Scene.AddForce(index,Force);
    % 
    %     % index = 202; Force = [0;0;0;0;0;0.5];
    %     % Scene = Scene.AddForce(index,Force);
    % end
    %%Solve system
    % Solver = StaticSolver(Scene);
    % Baseframevector = [0.5-0.5*cos(5*t);pi/2+0.5*sin(5*t);0;0;0;0];
    % index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
    % Scene = Scene.AddBoundaryCondition(index,target,mode);

    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Solver.Num_iteration = 1;
    Scene = Solver.NewtonRaphson();
    % if k == 10
        Scene = Scene.DisplayScene();
        axis([-1.5 1.5 -0.5 0.5 -2 1])
        title(['Time: ', num2str(t, '%.2f'), ' s']);
    %     filename = fullfile(outputFolder, sprintf('frame%04d.png', i));
    %     saveas(gcf, filename);
    %     k = 0;
    % end
    energy(i) = Scene.Energy;
    t = t+dt;
    k = k+1;
    % 保存图像
end

% % 4. 读取保存的图像文件列表并调试
% imageFiles = dir(fullfile(outputFolder, 'frame*.png'));
% if isempty(imageFiles)
%     error('未找到任何帧图像，请检查 "%s" 文件夹中是否有 PNG 文件。', outputFolder);
% end
% fprintf('共找到 %d 帧图像，将用于写入视频。\n', numel(imageFiles));
% 
% % 按文件名排序
% [~, idx] = sort({imageFiles.name});
% imageFiles = imageFiles(idx);
% 
% % 5. 创建并打开 VideoWriter 对象
% v = VideoWriter(videoFilename, 'Motion JPEG AVI');  % 指定 AVI 格式和编码
% v.FrameRate = 50;
% open(v);
% 
% % 6. 将每帧图像写入视频
% for k = 1:numel(imageFiles)
%     img = imread(fullfile(outputFolder, imageFiles(k).name));
%     writeVideo(v, img);
% end
% 
% % 7. 关闭 VideoWriter
% close(v);
% 
% fprintf('视频已保存为：%s （共 %d 帧，帧率 %d fps）\n', videoFilename, numel(imageFiles), frameRate);