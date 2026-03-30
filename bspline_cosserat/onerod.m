close all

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
Rod1.Radius = [0.05 0.01];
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
Scene = Scene.AddObject(Rod2);
Scene = Scene.AddObject(Rod1);



%%Display topology
% Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);

%%Add boundary conditions
Baseframevector = [0;0*pi/2;0;0;0;0];
index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

index1 = 2; index2 = 3; mode = [1;1;1;1;1;1];
gr = eye(4);
Scene = Scene.AddConnection([index1;index2],gr,mode);

% tension = 0; indexpairs = [20;50];
% cable = CreateCable(indexpairs);
% Scene = Scene.AddObject(cable);

Scene.Gra = [0;0;0;0;0;-0*9.80];
%%Initial scene
for i = 1:100
    Solver = StaticSolver(Scene);
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;
    Scene = Scene.DisplayScene();
end
Scene = Scene.DisplayScene();

t = 0; tend = 100; dt = 0.01;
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
    if t>0
        tp = t-0;
        % Baseframevector = [2*tp;0*pi/2+0*0.5*sin(5*tp);0;0;0;0];
        % if norm(Baseframevector)>2*pi-1
        %     Baseframevector = [2*pi-1;0;0;0;0;0];
        % end
        index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
        Scene = Scene.AddBoundaryCondition(index,target,mode);
    end
    % index = 48; Force = [0;0;0;0.01;0;0];
    % Scene = Scene.AddForce(index,Force);
    % Scene.Objects{end}.tension = min(20*t,20);
    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Solver.Num_iteration = 1;
    Scene = Solver.NewtonRaphson();
    Scene = Scene.DisplayScene();
    axis([-1.2 1.2 -1.2 1.2 -2 0.6])
    title(['Time: ', num2str(t, '%.2f'), ' s']);
    t = t+dt;
end