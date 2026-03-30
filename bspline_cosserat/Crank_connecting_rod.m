close all
%%%%%%%%rigid body
vertices1  = 0.1*[0    0    0    0;
                 cos(0)  cos(2*pi/3)  cos(4*pi/3)  0;
                 sin(0)  sin(2*pi/3)  sin(4*pi/3)  0];
vertices2 = vertices1;
vertices2(1,:) = 0.01*ones(1,4);
vertices = [vertices1 vertices2];
Baseframevector = [0;0;-pi/2; 0;0;0];
Rigidbody1 = CreateRigidbody(Baseframevector,vertices);

Rod1 = CreateRod('rigidrod');
Rod1.Material.color = 'r';
Rod1.Baseframevector = [0;0;-pi/2;0;0.1;0];
Rod1.Length = 0.1;
Rod1.Radius = [0.025 0.025]; 
Rod1 = Updatepara(Rod1);

Rod2 = CreateRod('rigidrod');
Rod2.Material.color = 'r';
Rod2.Baseframevector = [0;0;0;0.1;-0.01;0];
Rod2.Length = 0.2;
Rod2.Radius = [0.005 0.005]; 
Rod2 = Updatepara(Rod2);


Rod3 = CreateRod('softrod');
Rod3.Material.color = 'b';
Rod3.Baseframevector = [0;pi/2;0;0.3;-0.01;0];
Rod3.Length = 0.4;
Rod3.Radius = [0.015 0.015]; 
Rod3.Material.E = 3000e3; 
Rod3 = Updatepara(Rod3);

%%Create scene
Scene = CreateScene();

%%Add objects
Scene = Scene.AddObject(Rigidbody1);
Scene = Scene.AddObject(Rod1);
Scene = Scene.AddObject(Rod2);
Scene = Scene.AddObject(Rod3);

%%Display topology
Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);

%%Add boundary conditions
index = 10; target = [0;0;-pi/2;0;0;0]; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

index = 63; target = [0;pi/2;0;0.3;-0.01;-0.4]; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

index1 = 4; index2 = 10; mode = [1;1;1;1;1;1];
Scene = Scene.AddConnection([index1;index2], mode);

index1 = 5; index2 = 11; mode = [0;0;0;1;1;1];
Scene = Scene.AddConnection([index1;index2], mode);

index1 = 12; index2 = 13; mode = [1;0;1;1;1;1];
Scene = Scene.AddConnection([index1;index2], mode);

Scene.Gra = [0;0;0;0;0;0];
%%Initialize scene
for i = 1:10
    Solver = StaticSolver(Scene);
    Scene = Solver.NewtonRaphson();
    Scene = Scene.DisplayScene();
end
Scene = Scene.DisplayScene();

t = 0; tend = 100; dt = 0.02;
while t<tend
    %%Add boundary conditions
    if t>0.5
        tp = t-0.5;
        R = expm(vector_tilde([0;0;-pi/2;0;0;0]))*expm(vector_tilde([2*tp;0;0;0;0;0]));
        target = [vector_inverse_tilde(logm(R));0;0;0];
        index = 10;  mode = [1;1;1;1;1;1];
        Scene = Scene.AddBoundaryCondition(index,target,mode);
    end

    Solver = DynamicSolver(Scene);
    Solver.dt = dt;
    Solver.Num_iteration = 3;
    Scene = Solver.NewtonRaphson();
    Scene = Scene.DisplayScene();
    axis([-0.1 0.32 -0.2 0.2 -0.5 0.1])
    title(['Time: ', num2str(t, '%.2f'), ' s']);
    t = t+dt;
end