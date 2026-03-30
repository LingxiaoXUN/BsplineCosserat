close all

% 设定保存图像的文件夹
% outputFolder = 'D:\Post-doc\workspace\bspline_cosserat\video\energy';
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
Rod1.Material.E = 2000e3; 
Rod1.Material.mu = 0; 
Rod1.Radius = [0.05 0.03];
Rod1.Baseframevector = [0;0*pi/2;0;0;0;0];
Rod1.Num_int = 20;
Rod1.Num_element = 1;
Rod1.NurbsSetting = [8,4,6];
Rod1 = Updatepara(Rod1);


Rod2 = CreateRod('rigidrod');
Rod2.Material.color = 'r';
Rod2.Baseframevector = [0;0*pi/2;0;0;0;0];
Rod2.Length = 0.5;
Rod2.Radius = [0.1 0.05]; 
Rod2 = Updatepara(Rod2);

%%Create scene
Scene = CreateScene();

%%Add objects
% Scene = Scene.AddObject(Rod2);
Scene = Scene.AddObject(Rod1);



%%Display topology
% Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);

%%Add boundary conditions
Baseframevector = [0;0*pi/2;0;0;0;0];
index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

% index1 = 2; index2 = 3; mode = [1;1;1;1;1;1];
% gr = eye(4);
% Scene = Scene.AddConnection([index1;index2],gr,mode);

% tension = 0; indexpairs = [20;50];
% cable = CreateCable(indexpairs);
% Scene = Scene.AddObject(cable);

Scene.Gra = [0;0;0;0;0;-0*9.80];
index = 21; Force = [0;0;0;0;0;10];
Scene = Scene.AddForce(index,Force);
%%Initial scene
for i = 1:20
    Solver = StaticSolver(Scene);
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;
    Scene = Scene.DisplayScene();
end
Scene = Scene.DisplayScene();
z = Scene.a_list(6,end);
energy = 0;
t = 0; tend = 30; dt = 0.005; i = 1; tt = zeros(1);
k = 2;
while t<tend

    %%Add boundary conditions
    % if t>0.5
    %     %%Add external forces
    %     index = 101; Force = [0;0;0;0;0;0];
    %     Scene = Scene.AddForce(index,Force);
    % 
    % end
    %%Solve system
    % Solver = StaticSolver(Scene);
    % if t>3.14
    %     t
    % end
    index = 21; Force = [0;0;0;0;0;0];
    Scene = Scene.AddForce(index,Force);
    if t>0
        tp = t-0;
        % Baseframevector = [2*tp;0*pi/2+0*0.5*sin(5*tp);0;0;0;0];
        % if norm(Baseframevector)>2*pi-1
        %     Baseframevector = [2*pi-1;0;0;0;0;0];
        % end
        index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
        Scene = Scene.AddBoundaryCondition(index,target,mode);
    end
    % Scene.Objects{end}.tension = min(20*t,20);
   
    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Solver.Num_iteration = 1;
    Scene = Solver.NewtonRaphson();
    % if k == 2
    %     Scene = Scene.DisplayScene();
    %     axis([-0.1 1.2 -0.5 0.5 -0.5 0.5])
    %     title(['Time: ', num2str(t, '%.2f'), ' s']);
    %     view(20,10)
    % 
    %     % 保存关键帧
    %     filename = fullfile(outputFolder, sprintf('frame%04d.png', i));
    %     print(gcf, filename, '-dpng', '-r300'); % 导出高分辨率图片，300 DPI
    %     k = 0;
    % end
    
    t = t+dt;
    tt(i) = t;
    energy(i) = Scene.Energy;
    z(i) = Scene.a_list(6,end);
    i = i+1;
    k = k+1;
end