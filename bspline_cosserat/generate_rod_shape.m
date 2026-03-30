close all

s = linspace(0,1*pi,100);
r = 0.08;
p_node = zeros(3,100);
for i =1:100
    p_node(:,i) = r*[0.7*sin(s(i));1*cos(s(i));0];
end
% p_node = [0 1 ;
%           0 10 ;
%          -1 0 ];
% NumNodes = length(p_node);
% p_node = p_node(:);
NumNodes = 10;
Order = 3;
Num_int = 20;


Geo_rod = Geo_NURBSrod(p_node,NumNodes,Order,Num_int);

Geo_rod = Geo_rod.plot_Nurbsrod();

rod = CreateRod2('softrod',Geo_rod);
rod.Material.crossection = 'rectangle';
rod.Material.rectangle = 1*[0.2 0.01];
rod.Material.E = 5000000e3; 
rod.Material.mu = 100; 
rod.Material.ro = 1000; 
% rod.Radius = [0.003 0.003];
rod = Updatepara(rod);

Rod1 = CreateRod('softrod');
Rod1.Material.E = 1000e3; 
Rod1.Material.color = 'r';
Rod1.Material.mu = 100; 
Rod1.Material.ro = 10; 
Rod1.Radius = [0.05 0.05];
Rod1.Baseframevector = [0;0;0;0;0.2;0];
Rod1.Num_int = 50;
Rod1.Num_element = 1;
Rod1.NurbsSetting = [5,4,6];
Rod1 = Updatepara(Rod1);

%%Create scene
Scene = CreateScene();

%%Add objects
Scene = Scene.AddObject(rod);
% Scene = Scene.AddObject(Rod1);



%%Display topology
% Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);

%%Add boundary conditions
Baseframevector = [0;0;0;0;0;0];
index = 1; target = Baseframevector; mode = [0;0;0;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

Baseframevector = [0;0;0;0;0.2;0];
index = 52; target = Baseframevector; mode = [1;1;1;1;1;1];
% Scene = Scene.AddBoundaryCondition(index,target,mode);

Scene.Gra = [0;0;0;0;0;-100*9.81];
%%Initial scene
for i = 1:10
    % index = 51; Force = [0;0;0;0;0.01*i;0];
    % Scene = Scene.AddForce(index,Force);
    Solver = StaticSolver(Scene);
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;
    Scene = Scene.DisplayScene();
    axis([-1 1 -1 1 -0.5 0.5])
end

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
    % Baseframevector = [0.5-0.5*cos(5*t);pi/2+0.5*sin(5*t);0;0;0;0];
    % index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
    % Scene = Scene.AddBoundaryCondition(index,target,mode);
    % index = 48; Force = [0;0;0;0.01;0;0];
    % Scene = Scene.AddForce(index,Force);
    % Scene.Objects{end}.tension = min(20*t,20);
    % if t<6.5
    %     Baseframevector = [1*t;0;0;0;0;0];
    % end
    % index = 1; target = Baseframevector; mode = [1;1;1;1;1;1];
    % Scene = Scene.AddBoundaryCondition(index,target,mode);

    % Baseframevector = [1*t;0;0;0;0.2;0];
    % index = 52; target = Baseframevector; mode = [1;1;1;1;1;1];
    % Scene = Scene.AddBoundaryCondition(index,target,mode);

    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Solver.Num_iteration = 1;
    Scene = Solver.NewtonRaphson();
    Scene = Scene.DisplayScene();
    axis(1*[-0.2 0.2 -0.2 0.2 -0.2 0.1])
    title(['Time: ', num2str(t, '%.2f'), ' s']);
    t = t+dt;
end
% Scene = Scene.DisplayScene();