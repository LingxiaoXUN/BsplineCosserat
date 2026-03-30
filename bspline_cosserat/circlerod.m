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

Rod1 = CreateRod();
Rod1.Material.E = 1000e3; 
Rod1.Radius = [0.05 0.01];
Rod1.Baseframevector = [0;pi/2;0;0;0;0];
Rod1.Num_int = 50;
Rod1 = Updatepara(Rod1);

%%Create scene
Scene = CreateScene();

%%Add objects
Scene = Scene.AddObject(Rod1);



%%Display topology
Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);

%%Add boundary conditions
Baseframevector = [0;pi/2;0;0;0;0];
index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);



%%Initial scene
for i = 1:10
    Solver = StaticSolver(Scene);
    Scene = Solver.NewtonRaphson();
end
Scene = Scene.DisplayScene();

t = 0; tend = 100; dt = 0.01;
while t<tend

    %%Add boundary conditions
    %%Solve system
    % Solver = StaticSolver(Scene);
    Baseframevector = [0.5-0.5*cos(5*t);pi/2+0.5*sin(5*t);0;0;0;0];
    index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
    Scene = Scene.AddBoundaryCondition(index,target,mode);
    if t>0.5
        index = 1; target = Baseframevector; mode = [0;0;0;1;0;0];
        Scene = Scene.AddBoundaryCondition(index,target,mode);
    end

    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Scene = Solver.NewtonRaphson();
    Scene = Scene.DisplayScene();
    axis([-1 1 -1 1 -2 0.1])
    title(['Time: ', num2str(t, '%.2f'), ' s']);
    t = t+dt;
end