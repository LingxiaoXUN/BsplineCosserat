classdef StaticSolver
    properties
        z
        lambda
        display
        Scene
        Num_iteration
        norm_e
    end
    methods
        function Solver = StaticSolver(Scene)
            % Num_eqBC = length(Scene.BoundaryConditions.BC);
            % Num_eqCN = length(Scene.Connections.CN);           
            Solver.display = 0;
            Solver.Scene = Scene;
            Solver.Num_iteration = 1;
        end
        function Solver = NewtonRaphson(Solver)
            k = 0;
            kmax = Solver.Num_iteration;
            norme = 10;
            norme_min = 0.001;
            while k<kmax && norme>norme_min                
                Solver.Scene = Solver.Scene.UpdateScene();
                Solver.z = Solver.Scene.z;
                Solver.lambda = Solver.Scene.lambda;
                Num_z = length(Solver.z);
                Num_lambda = length(Solver.lambda);
                K_global = Solver.Scene.K_global;
                F_int = Solver.Scene.F_int;
                F_ext = Solver.Scene.ExternalForces.F_ext;
                dF_extdz = Solver.Scene.ExternalForces.dF_extdz;
                BC = Solver.Scene.BoundaryConditions.BC;
                BCg = Solver.Scene.BoundaryConditions.BCg;
                CN = Solver.Scene.Connections.CN;
                CNg = Solver.Scene.Connections.CNg;
                Act = Solver.Scene.Actuations.BC;
                Actg = Solver.Scene.Actuations.BCg;
                Constraints = [BC;CN;Act];
                Constraintsg = [BCg;CNg;Actg];
                x = [Solver.z;Solver.lambda];
                dy = F_int-F_ext+Constraintsg'*Solver.lambda;
                f = [1*dy;1*Constraints];
                norme = norm(f);
                b = 2e-2;
                if  norme< 1e-10
                    b = 1e-1;
                end
                Jaco = [1*K_global-1*dF_extdz+b*eye(Num_z) Constraintsg';
                        1*Constraintsg zeros(Num_lambda)];
                % Jaco = sparse(Jaco);
                
                % A = (Jaco+Jaco')/2;
                A = sparse(Jaco);
                % [L, D, P] = ldl(A);
                % 
                % % 先用P变换b
                % bp = -P* f;
                % 
                % % 解Ly = bp
                % y = L \ bp;
                % 
                % % 解Dz = y
                % v = D \ y;
                % 
                % % 解L'x = z
                % dx1 = L' \ v;
                % tic
                % dA = decomposition(A,'ldl');
                % dx1 = -dA\f;
                % t1 = toc;
                dx = -A\f;
                % t21 = toc;
                % t2 = t21 - t1;
                % w = [1e-2*ones(Num_z,1);1e-2*ones(Num_lambda,1)];
                % Haissen = Jaco'*Jaco+diag(w)*eye(Num_z+Num_lambda);
                % dx = -Haissen\(Jaco'*f);
                % % M = ichol(Jaco);
                % [L, U] = ilu(-Jaco);
                % dx = pcg(-Jaco, f, 1e-6, 100, L, U);
                x = x+1*dx;
                Solver.z = x(1:Num_z);
                Solver.lambda = x(Num_z+1:end);
                % Solver.Scene = Solver.Scene.UpdateScene();
                Solver.Scene.z = Solver.z;
                Solver.Scene.lambda = Solver.lambda;
                % Scene = Solver.Scene;
                normdx = norm(dx);
                Solver.norm_e = norme;
                k = k+1;
                %%display the iterate solution
                if Solver.display == 1
                    Solver.Scene = Solver.Scene.DisplayScene();
                end
            end
            fprintf('%-5s %-10s %-10s\n', 'step', 'error', 'norm(dx)');
            fprintf('%s\n', repmat('-', 1, 25));
            fprintf('%-5d %-10.5f %-10.5f\n', k, norme, normdx);
        end
    end
end