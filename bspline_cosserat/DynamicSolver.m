classdef DynamicSolver
    properties
        z
        zdot
        zddot
        t
        dt
        lambda
        display
        Scene
        Num_iteration
    end
    methods
        function Solver = DynamicSolver(Scene)
            % Num_eqBC = length(Scene.BoundaryConditions.BC);
            % Num_eqCN = length(Scene.Connections.CN);           
            Solver.display = 0;
            Solver.Scene = Scene;
            Solver.z = Scene.z;
            Solver.zdot = Scene.zdot;
            Solver.zddot = Scene.zddot;
            Solver.lambda = Scene.lambda;
            Solver.Num_iteration = 1;
            Solver.t = Scene.t;
            Solver.dt = 0.01;
        end
        function Scene = NewtonRaphson(Solver)
            k = 0;
            kmax = Solver.Num_iteration;
            norme = 10;
            norme_min = 0.002;
            Gra = Solver.Scene.Gra;
            h = Solver.dt;
            z_ = Solver.z;
            zdot_ = Solver.zdot;
            zddot_ = Solver.zddot;
            while k<kmax && norme>norme_min                
                Solver.Scene = Solver.Scene.UpdateScene();
                Solver.z = Solver.Scene.z;
                Solver.zdot = Solver.Scene.zdot;
                Solver.lambda = Solver.Scene.lambda;
                Num_z = length(Solver.z);
                Num_lambda = length(Solver.lambda);
                M = Solver.Scene.M;
                K = Solver.Scene.K_global;
                D = Solver.Scene.D;
                C = Solver.Scene.C;
                dCdz = Solver.Scene.dCdz;
                dCdzdot = Solver.Scene.dCdzdot;
                F_int = Solver.Scene.F_int;
                F_diss = Solver.Scene.F_diss;
                F_ext = Solver.Scene.ExternalForces.F_ext;
                F_gra = Solver.Scene.F_gra;
                BC = Solver.Scene.BoundaryConditions.BC;
                BCg = Solver.Scene.BoundaryConditions.BCg;
                CN = Solver.Scene.Connections.CN;
                CNg = Solver.Scene.Connections.CNg;
                Act = Solver.Scene.Actuations.BC;
                Actg = Solver.Scene.Actuations.BCg;
                Constraints = [BC;CN;Act];
                Constraintsg = [BCg;CNg;Actg];
                % x = [Solver.z;Solver.zdot;Solver.lambda];
                % dy = M*(2*(Solver.zdot-zdot_)-h*zddot_)+h*(C+F_diss+F_int-F_ext-F_gra*Gra+Constraintsg'*Solver.lambda);
                % implicit = Solver.z-z_-h*Solver.zdot;
                % f = [dy;1*Constraints;1*implicit];
                % Jaco = [1*h*K+0*h*dCdz 2*M+0*h*(1*dCdzdot+D) h*Constraintsg';
                %         1*Constraintsg zeros(Num_lambda,Num_z) zeros(Num_lambda);
                %         1*eye(Num_z) -1*h*eye(Num_z) zeros(Num_z,Num_lambda)];
                % Jaco = sparse(Jaco);
                % dx = -Jaco\f;
                % % dx = -Jaco^(-1)*f;
                % x = x+1*dx;
                % 
                % Solver.z = x(1:Num_z);
                % Solver.zdot = x(Num_z+1:2*Num_z);
                % Solver.zddot = 2*(Solver.zdot - zdot_)/h - zddot_;
                % Solver.lambda = x(2*Num_z+1:end);

                Kv = [M+1*h^2*K Constraintsg';
                      Constraintsg zeros(Num_lambda)];

                f = [(M*(Solver.zdot-zdot_)+h*(C+F_diss+F_int-F_ext-F_gra*Gra+Constraintsg'*Solver.lambda));Constraints];
                x = -Kv\f;
                Solver.zdot = Solver.zdot + x(1:Num_z);
                Solver.lambda = x(Num_z+1:end);
                Solver.z = z_ + h*Solver.zdot;
                dx = 0;
                Solver.Scene = Solver.Scene.UpdateScene();
                Solver.Scene.z = Solver.z;
                Solver.Scene.zdot = Solver.zdot;
                Solver.Scene.zddot = Solver.zddot;
                Solver.Scene.lambda = Solver.lambda;
                normdx = norm(dx);
                norme = norm(f);
                k = k+1;
                %%display the iterate solution
                if Solver.display == 1
                    Scene = Scene.DisplayScene();
                end
            end
            Scene = Solver.Scene;
            Solver.t = Solver.t + Solver.dt;
            Scene.t = Solver.t;
            fprintf('%-6s %-6s %-10s %-10s %-10s\n', 't', 'step', 'error', 'norm(dx)', 'Energy');
            fprintf('%s\n', repmat('-', 1, 45));
            fprintf('%-6.2f %-6d %-10.5f %-10.5f %-10.5f\n', Solver.t, k, norme, normdx, Scene.Energy);
        end
    end
end