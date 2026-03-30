close all

% 设定保存图像的文件夹
outputFolder = 'D:\Post-doc\workspace\bspline_cosserat\video\finger';
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% untitled4
%%%%%%%%rigid body
vertices1  = 0.1*[0.5 0.5 0 0;
                  1 -1 -1 1;
                    0 0 0 0];
vertices2 = 0.1*[0.5 0.5 -1 -1 -0.5;
                 1 -1 -1 1 0;
                 1 1 1 1 1];
vertices3 =  0.1*[-1 -1 -0.5;
                  -1 1 0;
                   2.5 2.5 2.5];
vertices4 =  0.1*[0.5 0.5 -0 -0 0;
                  1 -1 -1 1 0;
                    3.5 3.5 3.5 3.5 3.5];
vertices = [vertices1 vertices2 vertices3 vertices4 zeros(3,1)];
Baseframevector = [-0.5*pi;0;0; -0.1;0.1;0];
Rigidbody = CreateRigidbody(Baseframevector,vertices);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vertices1  = 0.1*[0.5 0.5 0 0;
                  1 -1 -1 1;
                    0 0 0 0];
vertices2 = 0.1*[0.5 0.5 -1 -1 -0.5;
                 1 -1 -1 1 0;
                 -1 -1 -1 -1 -1];
vertices3 = vertices2;
vertices3(3,:) = -0.4*ones(1,5);
vertices = [vertices1 vertices2 vertices3 zeros(3,1)];
Baseframevector2 = [-0.5*pi;0;0; -0.1;-0.1;0];
Rigidbody2 = CreateRigidbody(Baseframevector2,vertices);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vertices1  = 0.1*[0.5 0.5 0 0;
                  1 -1 -1 1;
                    0 0 0 0];
vertices2 = 0.1*[0.5 0.5 -1 -1 -0.5;
                 1 -1 -1 1 0;
                 1 1 1 1 1];
vertices3 =  0.1*[-1 -1;
                  -1 1;
                   2 2];
vertices4 =  0.1*[0.5 0.5 -0.5 -0.5;
                  1 -1 -1 1;
                    3 3 3 3];
vertices = [vertices1 vertices2 vertices3 vertices4 zeros(3,1)];
Baseframevector = [-0.5*pi;0;0; -0.1;0.6;0];
Rigidbody3 = CreateRigidbody(Baseframevector,vertices);

% rod2 = rod;
rod1.Baseframevector = [0;0;0;0;0.6;0];
rod1 = Updatepara(rod1);


Scene = CreateScene();

%%Add objects;
Scene = Scene.AddObject(rod2);
Scene = Scene.AddObject(Rigidbody);
Scene = Scene.AddObject(Rigidbody2);
Scene = Scene.AddObject(Rigidbody3);
Scene = Scene.AddObject(rod2);

%%Display topology
% Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);
axis([-0.2 0.1 -0.4 0.9 -0.2 0.2])

%%Add boundary conditions
index = 53; target = Baseframevector2; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

index1 = 1; index2 = 39; mode = [1;1;1;1;1;1];
dR = expm(vector_tilde([-0.5*pi;0;0]));
pr = [-0.05;-0.01;0];
gr = [dR pr;zeros(1,3) 1];
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 21; index2 = 54; mode = [1;1;1;1;1;1];
dR = expm(vector_tilde([0;0;pi]))*expm(vector_tilde([-0.5*pi;0;0]));
pr = [0.05;-0.01;0];
gr = [dR pr;zeros(1,3) 1];
Scene = Scene.AddConnection([index1;index2],gr,mode);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
index1 = 71; index2 = 70; mode = [1;1;1;1;1;1];
dR = expm(vector_tilde([-0.5*pi;0;0]));
pr = [-0.05;-0.01;0];
gr = [dR pr;zeros(1,3) 1];
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 91; index2 = 38; mode = [1;1;1;1;1;1];
dR = expm(vector_tilde([0;0;pi]))*expm(vector_tilde([-0.5*pi;0;0]));
pr = [0.05;-0.01;0];
gr = [dR pr;zeros(1,3) 1];
Scene = Scene.AddConnection([index1;index2],gr,mode);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tension = 0; indexpairs = [30 63;48 33];
cable = CreateCable(indexpairs);
Scene = Scene.AddObject(cable);

% Baseframevector = [0;0;0;0;0.2;0];
% index = 52; target = Baseframevector; mode = [1;1;1;1;1;1];
% Scene = Scene.AddBoundaryCondition(index,target,mode);

Scene.Gra = [0;0;0;0;0;0];
%%Initial scene
for i = 1:10
    % Scene.Objects{end}.tension = min(5*i,400);
    Solver = StaticSolver(Scene);
    Solver.Num_iteration = 2;
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;
    Scene = Scene.DisplayScene();
    axis([-1 0.12 -0.1 1.3 -0.2 0.2])
end
Scene.Gra = [0;0;0;0;0;-0*9.81];
t = 0; tend = 100; dt = 0.01;
plist = zeros(2,1);
i = 1;
while t<tend
    % Scene.Objects{end}.tension = 1000*t;
    % if 1000*t > 3300
    %     Scene.Objects{end}.tension = 3300;
    % end
    Scene.Objects{end}.tension = -(3300/2)*cos(t)+(3300/2);
    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Solver.Num_iteration = 3;
    Scene = Solver.NewtonRaphson();
    Scene = Scene.DisplayScene();
    % tan = (Scene.a_list(4,69)-Scene.a_list(4,37))/(Scene.a_list(5,69)-Scene.a_list(5,37));
    % thetalist(i) = atan(tan);
    plist(:,i) = Scene.a_list(4:5,68); 
    axis([-1 0.12 -0.1 1.3 -0.2 0.2])
    view(40,60)
    title(['Time: ', num2str(t, '%.2f'), ' s']);

    % 保存关键帧
    filename = fullfile(outputFolder, sprintf('frame%04d.png', i));
    print(gcf, filename, '-dpng', '-r300'); % 导出高分辨率图片，300 DPI

    t = t+dt;
    i = i+1;
end
