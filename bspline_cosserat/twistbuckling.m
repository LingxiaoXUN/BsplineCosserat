close all

% 设定保存图像的文件夹
outputFolder = 'D:\Post-doc\workspace\bspline_cosserat\video\twist2';
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

topcover = CreateRod('rigidrod');
topcover.Material.ro = 1; 
topcover.Material.color = [0.5 0.5 0.5];
r = 0.3;
topcover.Radius = [r r];
topcover.Length = 0.05;
topcover.Baseframevector = [0;-pi/2;0;0;0;-0.05];
topcover = Updatepara(topcover);

lowcover = topcover;
lowcover.Baseframevector = [0;-pi/2;0;0;0;0.8];
lowcover = Updatepara(lowcover);

r = 0.25;

Rod1 = CreateRod('softrod');
Rod1.Material.E = 100e3; 
Rod1.Material.mu = 10; 
Rod1.Material.ro = 0.1; 
Rod1.Radius = [0.04 0.04];
Rod1.Length = 0.8;
Rod1.Baseframevector = [0;-pi/2;0;r*cos(pi/4);r*sin(pi/4);0];
Rod1.Num_int = 50;
Rod1.Num_element = 1;
Rod1.NurbsSetting = [21,2,6];
Rod1 = Updatepara(Rod1);

Rod2 = Rod1;
Rod2.Baseframevector = [0;-pi/2;0;r*cos(3*pi/4);r*sin(3*pi/4);0];
Rod2 = Updatepara(Rod2);

Rod3 = Rod1;
Rod3.Baseframevector = [0;-pi/2;0;r*cos(-3*pi/4);r*sin(-3*pi/4);0];
Rod3 = Updatepara(Rod3);

Rod4 = Rod1;
Rod4.Baseframevector = [0;-pi/2;0;r*cos(-pi/4);r*sin(-pi/4);0];
Rod4 = Updatepara(Rod4);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%second part%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
topcover2 = topcover;
topcover2.Baseframevector = [0;-pi/2;0;0;0;-0.05-0.85];
topcover2 = Updatepara(topcover2);

lowcover2 = lowcover;
lowcover2.Baseframevector = [0;-pi/2;0;0;0;0.8-0.85];
lowcover2 = Updatepara(lowcover2);

Rod12 = Rod1;
Rod12.Baseframevector = [0;-pi/2;0;r*cos(pi/4);r*sin(pi/4);0-0.85];
Rod12 = Updatepara(Rod12);

Rod22 = Rod1;
Rod22.Baseframevector = [0;-pi/2;0;r*cos(3*pi/4);r*sin(3*pi/4);0-0.85];
Rod22 = Updatepara(Rod22);

Rod32 = Rod1;
Rod32.Baseframevector = [0;-pi/2;0;r*cos(-3*pi/4);r*sin(-3*pi/4);0-0.85];
Rod32 = Updatepara(Rod32);

Rod42 = Rod1;
Rod42.Baseframevector = [0;-pi/2;0;r*cos(-pi/4);r*sin(-pi/4);0-0.85];
Rod42 = Updatepara(Rod42);


%%Add objects
Scene = CreateScene();
Scene = Scene.AddObject(topcover);
Scene = Scene.AddObject(lowcover);
Scene = Scene.AddObject(Rod1);
Scene = Scene.AddObject(Rod2);
Scene = Scene.AddObject(Rod3);
Scene = Scene.AddObject(Rod4);

Scene = Scene.AddObject(topcover2);
Scene = Scene.AddObject(lowcover2);
Scene = Scene.AddObject(Rod12);
Scene = Scene.AddObject(Rod22);
Scene = Scene.AddObject(Rod32);
Scene = Scene.AddObject(Rod42);



%Display topology
Scene = Scene.UpdateScene();
Scene = DisplayTopology(Scene);
axis([-0.4 0.4 -0.4 0.4 -1 1])

%%Add boundary conditions
Baseframevector = [0;-pi/2;0;0;0;-0.05-0.85];
index = 209; target = Baseframevector; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

Baseframevector = [0;-pi/2;0;0;0;0.8];
index = 3; target = Baseframevector; mode = [1;1;1;1;1;1];
Scene = Scene.AddBoundaryCondition(index,target,mode);

index1 = 1; index2 = 5; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3; index2 = 55; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 1; index2 = 56; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3; index2 = 106; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 1; index2 = 107; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3; index2 = 157; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 1; index2 = 158; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3; index2 = 208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
index1 = 1+208; index2 = 5+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3+208; index2 = 55+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 1+208; index2 = 56+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3+208; index2 = 106+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 1+208; index2 = 107+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3+208; index2 = 157+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 1+208; index2 = 158+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

index1 = 3+208; index2 = 208+208; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
index1 = 1; index2 = 211; mode = [1;1;1;1;1;1];
a1 = Scene.a_list(:,index1); a2 = Scene.a_list(:,index2);
g1 = [expm(vector_tilde(a1(1:3))) a1(4:6); zeros(1,3) 1];
g2 = [expm(vector_tilde(a2(1:3))) a2(4:6); zeros(1,3) 1];
gr = g1^(-1)*g2;
Scene = Scene.AddConnection([index1;index2],gr,mode);

Baseframevector = [0;-pi/2;0;0;0;-0.05-0.85];
index = 1; target = Baseframevector; mode = [0;0;0;1;1;0];
Scene = Scene.AddBoundaryCondition(index,target,mode);

Scene.Gra = 0*[0;0;0;0;0;-9.80];
index = 1; Force = [0;0;2;0;0;0];
Scene = Scene.AddForce(index,Force);
%%Initial scene

for i = 1:20
    Solver = StaticSolver(Scene);
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;    
    % Scene = Scene.DisplayScene();
    axis([-0.5 0.5 -0.5 0.5 -1 1])
end
Scene = Scene.DisplayScene();
Scene = UpdateSceneInitialValue(Scene);

index = 1; Force = [0;0;0;0;0;0];
Scene = Scene.AddForce(index,Force);

for i = 1:10
    Solver = StaticSolver(Scene);
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;
    % Scene = Scene.DisplayScene();
    axis([-0.5 0.5 -0.5 0.5 -1 1])
end

t = 0; tend = 50; dt = 0.025;
i = 1;
k = 2;
F = zeros(6,1);
dh = zeros(1,1);
dh_ = 0;
while t<tend
    index = 3; 
    a1 = Scene.a_list(:,index);
    if i<10        
        R1 = expm(vector_tilde(a1(1:3)))*expm(vector_tilde([0;0;0]));
        phi1 = vector_inverse_tilde(logm(R1));
        Baseframevector = [phi1;a1(4:6)];        
    elseif dh_<1.5
        dh_ = dh_+0.001;
        Baseframevector = [phi1;a1(4:6)+[0;0;-0.001]];
    else
        break
    end
    target = Baseframevector; mode = [1;1;1;1;1;1];
    Scene = Scene.AddBoundaryCondition(index,target,mode);
    dh(:,i) = dh_;
    F(:,i) = Scene.lambda(1:6);
    % Solver = DynamicSolver(Scene);
    Solver = StaticSolver(Scene);
    % Solver.dt = dt;
    Solver.Num_iteration = 1;
    Solver = Solver.NewtonRaphson();
    Scene = Solver.Scene;


    % 保存关键帧
    if k == 3
        Scene = Scene.DisplayScene();
        axis([-0.5 0.5 -0.5 0.5 -1 1])
        title(['Time: ', num2str(t, '%.2f'), ' s']);
        filename = fullfile(outputFolder, sprintf('frame%04d.png', i));
        print(gcf, filename, '-dpng', '-r300'); % 导出高分辨率图片，300 DPI
        k = 0;
    end
    t = t+dt;
    k = k+1;
    i = i+1;
end
