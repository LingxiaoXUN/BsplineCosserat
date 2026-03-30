close all

% 设定保存图像的文件夹
outputFolder = 'D:\Post-doc\workspace\bspline_cosserat\video\manipulator';
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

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
Rod1.Material.E = 1000e3; 
Rod1.Material.mu = 10; 
Rod1.Material.ro = 500; 
Rod1.Radius = [0.04 0.02];
Rod1.Length = 1;
Rod1.Baseframevector = [0;pi/2;0;0;0;0];
Rod1.Num_int = 50;
Rod1.Num_element = 5;
Rod1.NurbsSetting = [5,3,6];
Rod1 = Updatepara(Rod1);

r = linspace(0.05,0.03,11);
d = linspace(0,Rod1.Length,11);
Rigidbody = {10};
%%%%%%%%rigid body
for i = 1:11
    vertices1  = r(i)*[0    0    0    0;
                      cos(0)  cos(2*pi/3)  cos(4*pi/3)  0;
                      sin(0)  sin(2*pi/3)  sin(4*pi/3)  0];
    vertices2 = vertices1;
    vertices2(1,:) = 0.01*ones(1,4);
    vertices = [vertices1 vertices2];
    Baseframevector = [0;pi/2;0; 0;0;-d(i)];
    Rigidbody{i} = CreateRigidbody(Baseframevector,vertices);
end

%%Create scene
Scene = CreateScene();

%%Add objects
Scene = Scene.AddObject(Rod1);
for i = 1:11
    Scene = Scene.AddObject(Rigidbody{i});
end
%%%%%%%%%%%% Add cable 1 %%%%%%%%%%%%
indexpairs = zeros(2,10);
index1 = 56; index2 = 60;
for i = 1:10
    indexpairs(:,i) = [index1;index2];
    index1 = index1+8; index2 = index2+8;
end
cable1 = CreateCable(indexpairs);
cable1.tension = 1e-5;
Scene = Scene.AddObject(cable1);
%%%%%%%%%%%% Add cable 2 %%%%%%%%%%%%
indexpairs = zeros(2,1);
index1 = 58; 
index2 = 62; 
for i = 1:10
    indexpairs(:,i) = [index1;index2];
    index1 = index1++8; index2 = index2+8;
end
cable2 = CreateCable(indexpairs);
cable2.tension = 1e-5;
Scene = Scene.AddObject(cable2);
%%%%%%%%%%%% Add cable 3 %%%%%%%%%%%%
indexpairs = zeros(2,10);
index1 = 57; index2 = 61;
for i = 1:10
    indexpairs(:,i) = [index1;index2];
    index1 = index1+8; index2 = index2+8;
end
cable3 = CreateCable(indexpairs);
cable3.tension = 1e-5;
Scene = Scene.AddObject(cable3);
%%%%%%%%%%%%
%%Display topology
% Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);

%%Add boundary conditions
Baseframevector = [0;pi/2;0;0;0;0];
index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

%%Add connections
index1 = 1; index2 = 55; mode = [1;1;1;1;1;1];
gr = eye(4);
for i = 1:11    
    Scene = Scene.AddConnection([index1;index2],gr,mode);
    index1 = index1+5; index2 = index2+8;
end

%%Initial scene
for i = 1:10
    Scene.Objects{end}.tension = min(0.1*i,1e-5);
    Solver = StaticSolver(Scene);
    Solver.Num_iteration = 1;
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;
    Scene = Scene.DisplayScene();
    axis([-0.5 0.5 -0.5 0.5 -1.2 0.1])
end
Scene = Scene.DisplayScene();
Scene.Gra = [0;0;0;0;0;-9.81];

t = 0.01; tend = 100; dt = 0.01;
i = 1;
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
    % Baseframevector = [0.5-0.5*cos(5*t);pi/2+0.5*sin(5*t);0;0;0;0];
    % index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
    % Scene = Scene.AddBoundaryCondition(index,target,mode);
    Scene.Objects{end}.tension = min(10*t,50);
    % Scene.Objects{end}.tension = 40;
    if t>7
        Scene.Objects{end}.tension = 0;
    end
    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Solver.Num_iteration = 1;
    Scene = Solver.NewtonRaphson();
    Scene = Scene.DisplayScene();
    axis([-0.5 0.5 -0.5 0.5 -1.2 0.1])
    title(['Time: ', num2str(t, '%.2f'), ' s']);
    view(18,38)

    filename = fullfile(outputFolder, sprintf('frame%04d.png', i));
    print(gcf, filename, '-dpng', '-r300'); % 导出高分辨率图片，300 DPI
    
    i = i+1;
    t = t+dt;
end