classdef CreateScene
    properties
        Objects
        BoundaryConditions
        ExternalForces
        Connections
        Actuations
        Cables
        t
        z
        zdot
        zddot
        lambda
        Jacobians
        dadz_list
        a_list
        gr_list
        F_int
        F_diss
        C
        D
        M
        dCdz
        dCdzdot
        K_global
        F_gra
        Energy
        Nodemark
        fig
        Gra
    end
    methods
        function Scene = CreateScene()
            Scene.Objects = {};
            Scene.Cables = {};
            Scene.BoundaryConditions = [];
            Scene.ExternalForces.index = [];
            Scene.ExternalForces.Force = [];
            Scene.ExternalForces.F_ext = [];
            Scene.ExternalForces.dF_extdz = [];
            Scene.Connections.indexpair = [];
            Scene.Connections.mode = [];
            Scene.Connections.CN = [];
            Scene.Connections.CNg = [];
            Scene.Connections.gr = [];
            Scene.Connections.lambda = [];
            Scene.Connections.lambda_col = [];
            Scene.BoundaryConditions.index = [];
            Scene.BoundaryConditions.target = [];
            Scene.BoundaryConditions.BC = [];
            Scene.BoundaryConditions.BCg = [];
            Scene.BoundaryConditions.mode = [];
            Scene.BoundaryConditions.lambda = [];
            Scene.BoundaryConditions.lambda_col = [];
            Scene.Actuations.index = [];
            Scene.Actuations.target = [];
            Scene.Actuations.BC = [];
            Scene.Actuations.BCg = [];           
            Scene = Scene.CreatFigure();
            Scene.Gra = [0;0;0;0;0;-9.81];
            Scene.t = 0;
        end
        function Scene = AddObject(Scene,obj)
            type = obj.type;
            %%注意顺序，先更新普通物体，再更新绳子
            if ~strcmp(type, 'cable')
                Scene.Objects{end+1} = obj;
                Scene.z = [Scene.z;obj.z];
                Scene.zdot = [Scene.zdot;obj.zdot];
                Scene.zddot = 0*Scene.zdot;
                Scene.a_list = [Scene.a_list obj.a_list];
                Scene.Jacobians = blkdiag(Scene.Jacobians,obj.J_global);
                Scene.dadz_list = blkdiag(Scene.dadz_list,obj.dadz);
                Scene.F_int = [Scene.F_int;obj.F_int];
                Scene.K_global = blkdiag(Scene.K_global,obj.K_global);
                Scene = Scene.UpdateScene();
            else
                Scene.Objects{end+1} = obj;
            end
        end
        function Scene = AddBoundaryCondition(Scene,index,target,mode)
            i = find(Scene.BoundaryConditions.index == index);
            if ~isempty(i)
                Scene.BoundaryConditions.target(:,i) = target;
                Scene.BoundaryConditions.mode(:,i) = mode;
            else
                Scene.BoundaryConditions.index = [Scene.BoundaryConditions.index index];
                Scene.BoundaryConditions.target = [Scene.BoundaryConditions.target target];
                Scene.BoundaryConditions.mode = [Scene.BoundaryConditions.mode mode];
                % Scene.BoundaryConditions.lambda = [Scene.BoundaryConditions.lambda zeros(sum(mode),1)];
                Scene.BoundaryConditions.lambda_col = [Scene.BoundaryConditions.lambda_col;zeros(sum(mode),1)];
                Scene.lambda = [Scene.BoundaryConditions.lambda_col;Scene.Connections.lambda_col];
            end
        end
        function Scene = DeleteBoundaryCondition(Scene,index)
            i = find(Scene.BoundaryConditions.index == index);
            Scene.BoundaryConditions.index(:,i) = [];
            Scene.BoundaryConditions.target(:,i) = [];
            Scene.BoundaryConditions.mode(:,i) = [];
            Scene.BoundaryConditions.lambda(:,i) = [];
        end
        function Scene = AddForce(Scene,index,Force)
            i = find(Scene.ExternalForces.index == index);
            if ~isempty(i)
                Scene.ExternalForces.Force(:,i) = Force;
            else
                Scene.ExternalForces.index = [Scene.ExternalForces.index index];
                Scene.ExternalForces.Force = [Scene.ExternalForces.Force Force];
            end
        end
        function Scene = AddConnection(Scene,indexpair,gr,mode)
            Scene.Connections.indexpair = [Scene.Connections.indexpair indexpair];
            Scene.Connections.mode = [Scene.Connections.mode mode];
            Scene.Connections.gr = [Scene.Connections.gr gr];
            % Scene.Connections.lambda = [Scene.Connections.lambda zeros(sum(mode),1)];
            Scene.Connections.lambda_col = [Scene.Connections.lambda_col;zeros(sum(mode),1)];
            Scene.lambda = [Scene.BoundaryConditions.lambda_col;Scene.Connections.lambda_col];
        end
        % function Scene = AddCable(Scene,cable)
        %     Scene.Cables{end+1} = cable;
        % end
        % function Scene = AddCableForce(Scene)
        %     for k = 1:numel(Scene.Cables)
        %         cable = Scene.Cables{k};
        %         indexpairs = cable.indexpairs;
        %         tension = cable.tension;
        %         for i = 1:size(indexpairs,2)
        %             index1 = indexpairs(1,i); index2 = indexpairs(2,i);
        %             p1 = Scene.a_list(4:6,index1); p2 = Scene.a_list(4:6,index2);
        %             d = p2-p1; tc = d/norm(d);
        %             Force1 = [0;0;0;tc*tension]; Force2 = [0;0;0;-tc*tension];
        %             Scene = Scene.AddForce(index1,Force1);
        %             Scene = Scene.AddForce(index2,Force2);
        %         end
        %     end
        % end
        function Scene = UpdateSceneInitialValue(Scene)
            numObj = length(Scene.Objects);
            k = 0; 
            for i = 1:numObj
                type = Scene.Objects{i}.type;
                numz = length(Scene.Objects{i}.z);
                %%注意顺序，先更新普通物体，再更新绳子
                if ismember(type, {'softrod', 'rigidrod'})
                    Scene.Objects{i}.z0 = Scene.z(k+1:k+numz);
                end
                k = k+numz;
            end
        end

        function Scene = UpdateScene(Scene)
            %%Update objects
            numObj = length(Scene.Objects);
            num_z = length(Scene.z);
            Scene.K_global = zeros(num_z);
            Scene.F_int = zeros(num_z,1);
            Scene.Energy = 0;
            k = 0; k2 = 0; k3 = 0; k4 = 0;
            for i = 1:numObj
                type = Scene.Objects{i}.type;
                %%注意顺序，先更新普通物体，再更新绳子
                if ~strcmp(type, 'cable')
                    numz = length(Scene.Objects{i}.z);
                    Scene.Objects{i}.z = Scene.z(k+1:k+numz);
                    Scene.Objects{i}.zdot = Scene.zdot(k+1:k+numz);
                    Scene.Objects{i} = Scene.Objects{i}.UpdateObj();
                    b = 6*(Scene.Objects{i}.Num_int+1);
                    Scene.Jacobians(k2+1:k2+b,k+1:k+numz) = Scene.Objects{i}.J_global;
                    Scene.dadz_list(k2+1:k2+b,k+1:k+numz) = Scene.Objects{i}.dadz;    
                    Scene.F_int(k+1:k+numz,:) = Scene.Objects{i}.F_int;
                    Scene.F_diss(k+1:k+numz,:) = Scene.Objects{i}.F_diss;
                    Scene.C(k+1:k+numz,:) = Scene.Objects{i}.C;
                    Scene.F_gra(k+1:k+numz,:) = Scene.Objects{i}.F_gra;
                    Scene.K_global(k+1:k+numz,k+1:k+numz) = Scene.Objects{i}.K_global;
                    Scene.D(k+1:k+numz,k+1:k+numz) = Scene.Objects{i}.D;
                    Scene.M(k+1:k+numz,k+1:k+numz) = Scene.Objects{i}.M;
                    Scene.dCdz(k+1:k+numz,k+1:k+numz) = Scene.Objects{i}.dCdz;
                    Scene.dCdzdot(k+1:k+numz,k+1:k+numz) = Scene.Objects{i}.dCdzdot;
                    numa = size(Scene.Objects{i}.a_list,2);
                    numb = size(Scene.Objects{i}.gr_list,2);
                    Scene.a_list(:,k3+1:k3+numa) = Scene.Objects{i}.a_list;
                    Scene.gr_list(:,k4+1:k4+numb) = Scene.Objects{i}.gr_list;
                    Scene.Energy = Scene.Energy+Scene.Objects{i}.TV-Scene.Gra'*Scene.Objects{i}.G;
                    k = k+numz; k2 = k2+b; k3 = k3+numa; k4 = k4+numb;
                else
                    %%更新绳子(绳子一定要在最后加)
                    Scene.Objects{i} = Scene.Objects{i}.UpdateCableForce(Scene);
                    Scene.F_int = Scene.F_int + Scene.Objects{i}.F_int;
                    Scene.K_global = Scene.K_global + Scene.Objects{i}.K;
                end
            end
            %%Update boundary conditions
            numBound = length(Scene.BoundaryConditions.index);
            Scene.BoundaryConditions.BC = [];
            Scene.BoundaryConditions.BCg = []; 
            for i = 1:numBound
                mode = Scene.BoundaryConditions.mode(:,i);
                num_mode = sum(mode);
                B = zeros(num_mode,6);
                col = 1;
                for j = 1:6
                    if mode(j) == 1
                        B(col,j) = 1;
                        col = col+1;
                    end
                end
                index = Scene.BoundaryConditions.index(i);
                target = Scene.BoundaryConditions.target(:,i);
                dadz = Scene.dadz_list(6*index-5:6*index,:);
                R_target = expm(vector_tilde(target(1:3)));
                a = Scene.a_list(:,index);
                phi = a(1:3);
                R = expm(vector_tilde(phi));
                Re = R_target'*R;
                phie = vector_inverse_tilde(logm(Re));
                BC = B*[phie;a(4:6)-target(4:6)];
                Te = so3_tangent_operator(phie);
                T = so3_tangent_operator(phi);
                dphie_dphi = Te^(-1)*T;
                dae_da = [dphie_dphi zeros(3);
                          zeros(3)    eye(3)];
                BCg = B*dae_da*dadz;
                % BC = B*(a-target);
                % BCg = B*dadz;
                Scene.BoundaryConditions.BC = [Scene.BoundaryConditions.BC;BC];
                Scene.BoundaryConditions.BCg = [Scene.BoundaryConditions.BCg;BCg];
                % Scene.BoundaryConditions.lambda_col = reshape(Scene.BoundaryConditions.lambda, [], 1);
            end
            %%Update external forces
            numForce = length(Scene.ExternalForces.index);
            Scene.ExternalForces.F_ext = zeros(k,1);
            Scene.ExternalForces.dF_extdz = zeros(num_z);
            for i = 1:numForce
                index = Scene.ExternalForces.index(i);
                Force = Scene.ExternalForces.Force(:,i);
                J = Scene.Jacobians(6*index-5:6*index,:);
                F_ext = J'*Force;
                phi = Scene.a_list(1:3,index);
                dBTc_da = so3_dBTc_da(phi, Force);
                dadz = Scene.dadz_list(6*index-5:6*index,:);
                dF_extdz = dadz'*dBTc_da*dadz;
                if i == 1
                    Scene.ExternalForces.F_ext = F_ext;
                    Scene.ExternalForces.dF_extdz = dF_extdz;
                else
                    Scene.ExternalForces.F_ext = Scene.ExternalForces.F_ext+F_ext;
                    Scene.ExternalForces.dF_extdz = Scene.ExternalForces.dF_extdz+dF_extdz;
                end
            end
            %%Update connections
            numConnection = size(Scene.Connections.indexpair,2);
            Scene.Connections.CN = [];
            Scene.Connections.CNg = [];
            for i = 1:numConnection
                mode = Scene.Connections.mode(:,i);
                B = zeros(sum(mode),6);
                col = 1;
                for j = 1:6
                    if mode(j) == 1
                        B(col,j) = 1;
                        col = col+1;
                    end
                end
                index1 = Scene.Connections.indexpair(1,i); 
                index2 = Scene.Connections.indexpair(2,i);
                gr = Scene.Connections.gr(:,4*i-3:4*i);
                Rr = gr(1:3,1:3);
                pr = gr(1:3,4);
                a1 = Scene.a_list(:,index1); 
                a2 = Scene.a_list(:,index2);

                phi1 = a1(1:3);
                R1 = expm(vector_tilde(phi1));
                phi2 = a2(1:3);
                R2 = expm(vector_tilde(phi2));
                Re = Rr'*R1'*R2;
                phie = vector_inverse_tilde(logm(Re));
                Te = so3_tangent_operator(phie);
                CN = B*([phie;R1'*(a2(4:6)-a1(4:6))-pr]);

                T1 = so3_tangent_operator(phi1);
                T2 = so3_tangent_operator(phi2);
                dphie_dphi1 = - Te^(-1)*R2'*R1*T1;
                dphie_dphi2 = Te^(-1)*T2;

                da1dz = Scene.dadz_list(6*index1-5:6*index1,:);
                da2dz = Scene.dadz_list(6*index2-5:6*index2,:);

                dae_da1 = [dphie_dphi1 zeros(3);
                          vector_tilde(R1'*(a2(4:6)-a1(4:6)))*T1    -R1'];

                dae_da2 = [dphie_dphi2 zeros(3);
                          zeros(3)    R1'];
                CNg = B*(dae_da1*da1dz+dae_da2*da2dz);
                % CN = B*(a1-a2);
                % CNg = B*(da1dz-da2dz);
                Scene.Connections.CN = [Scene.Connections.CN;CN];
                Scene.Connections.CNg = [Scene.Connections.CNg;CNg];
                % Scene.Connections.lambda_col = reshape(Scene.Connections.lambda, [], 1);
            end
            % Scene.lambda = [Scene.BoundaryConditions.lambda_col;Scene.Connections.lambda_col];
            % %%Update actuations
            % numAct = length(Scene.Actuations.index);
            % Scene.Actuations.BC = [];
            % Scene.Actuations.BCg = [];
            % for i = 1:numAct
            %     index = Scene.Actuations.index(i);
            %     target = Scene.Actuations.target(:,i);
            %     BCg = zeros(1,length(Scene.z));
            %     BCg(end) = 1;
            %     a = Scene.z(end);
            %     BC = a-target;
            %     Scene.Actuations.BC = [Scene.Actuations.BC;BC];
            %     Scene.Actuations.BCg = [Scene.Actuations.BCg;BCg];
            % end
            %%Update cables
            % Scene = Scene.AddCableForce();
        end
        function Scene = CreatFigure(Scene)
            scrsz = get(0,'ScreenSize');
            Scene.fig = figure('color','w','Position',[scrsz(3)/24 2*scrsz(4)/48 11*scrsz(3)/12 9*scrsz(4)/10]);
            hold on
            axis equal
            grid on
            xlabel('X [m]')
            ylabel('Y [m]')
            zlabel('Z [m]')
            view(30,30);
            axis equal
        end
        function Scene = DisplayTopology(Scene)
            % figure(Scene.fig)
            % hold on
            cla
            numObj = length(Scene.Objects);
            numdisc = size(Scene.a_list,2);
            for i = 1:numObj
                obj = Scene.Objects{i};
                if ismember(obj.type, {'softrod', 'rigidrod'})
                    [X,Y,Z] = Getcircle_rod(obj);
                    plot3(X(1:end),Y(1:end),Z(1:end),'k')
                    Scene.plotframe(obj.Baseframevector)
                elseif strcmp(obj.type, 'rigidbody')
                    [X,Y,Z] = Getsurface(obj);  
                    plot3(X(1:end-1),Y(1:end-1),Z(1:end-1),'k')
                    % Scene.plotframe(obj.Baseframevector)
                elseif strcmp(obj.type, 'concentric robot')
                    [X,Y,Z] = Getcircle_rod(obj.MainRods);
                    plot3(X(1:end),Y(1:end),Z(1:end),'k')
                    for j = 1:length(obj.SubRods)
                        [X,Y,Z] = Getcircle_rod(obj.SubRods{j});
                        plot3(X(1:end),Y(1:end),Z(1:end),'k')
                    end
                end     
            end
            p = Scene.a_list(4:6,:);
            % phi = Scene.a_list(1:3,:);
            for i = 1:numdisc
                pi = p(:,i);
                % phii = phi(:,i);
                % Ri = expm(vector_tilde(phii));
                % pi = pi+Ri*[0;0;R(i)];
                text(pi(1), pi(2), pi(3), sprintf('%d', i), 'FontSize', 8, 'Color', 'k');
            end
        end
        function Scene = DisplayScene(Scene)
            % figure(Scene.fig)
            % hold on
            cla
            numObj = numel(Scene.Objects);
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% display obj %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            for i = 1:numObj
                obj = Scene.Objects{i};
                if ismember(obj.type, {'softrod', 'rigidrod'})
                    [X,Y,Z] = Getcircle_rod(obj);
                    surf(X,Y,Z,'FaceColor', obj.Material.color, 'EdgeColor','none','FaceAlpha', 0.5)
                    patch(X(:,1),Y(:,1),Z(:,1), obj.Material.color, 'EdgeColor','none')
                    patch(X(:,end),Y(:,end),Z(:,end), obj.Material.color, 'EdgeColor','none')
                    Scene.plotframe(obj.Baseframevector)
                elseif strcmp(obj.type, 'rigidbody')
                    [X,Y,Z] = Getsurface(obj);
                    vertices = [X;Y;Z];
                    faces = obj.faces;
                    patch('Vertices', vertices','Faces', faces,'FaceColor',[1, 0.87, 0.68], 'EdgeColor','none')
                    Scene.plotframe(obj.Baseframevector)
                elseif strcmp(obj.type, 'concentric robot')
                    [X,Y,Z] = Getcircle_rod(obj.MainRods);
                    surf(X,Y,Z,'FaceColor','r', 'EdgeColor','none')
                    patch(X(:,end),Y(:,end),Z(:,end),'r', 'EdgeColor','none')
                    % Scene.plotframe(obj.MainRods.Baseframevector)
                    for j = 1:length(obj.SubRods)
                        [X,Y,Z] = Getcircle_rod(obj.SubRods{j});
                        % surf(X,Y,Z,'FaceColor',[0.3+0.2*j, 0.05+0.31*j, 1-0.25*j], 'EdgeColor','k')
                        surf(X,Y,Z,'FaceColor',[mod(j,2), 0.5, 0.7*mod(j+1,2)], 'EdgeColor','k')
                        patch(X(:,end),Y(:,end),Z(:,end),[mod(j,2), 0.5, 0.7*mod(j+1,2)], 'EdgeColor','none')
                        % Scene.plotframe(obj.SubRods{j}.Baseframevector)                       
                    end
                end
            end
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% display constraints %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            for i = 1:numObj
                obj = Scene.Objects{i};
                if strcmp(obj.type, 'cable')
                    indexpaire = obj.indexpairs;
                    tension = obj.tension;
                    N = size(indexpaire,2);
                    X = zeros(2,N); Y = zeros(2,N); Z = zeros(2,N);
                    for j = 1:N
                        p1 = Scene.a_list(4:6,indexpaire(1,j));
                        p2 = Scene.a_list(4:6,indexpaire(2,j));
                        X(1,j) = p1(1); X(2,j) = p2(1);
                        Y(1,j) = p1(2); Y(2,j) = p2(2);
                        Z(1,j) = p1(3); Z(2,j) = p2(3);
                    end
                    if tension>0
                        plot3(X,Y,Z,'r')
                    end
                end
            end
            material dull;   % 设置材质为光亮
            light('Position', [0 -2 2]);            % 添加一个光源
            % light('Position', [0 2 2]);            % 添加一个光源
            lighting gouraud; % 设置光照模型为Gouraud光照，以平滑渲染
            % ax = gca;
            % ax.Position = [-0.23 -0.22 1.5 1.5]; % [left bottom width height]
            drawnow
        end
    end
        methods (Static, Access = private)
            function plotframe(Baseframevector)
                phi = Baseframevector(1:3);
                R = expm(vector_tilde(phi));
                p = Baseframevector(4:6);
                b = 0.1;
                arrow3(p',p'+b*R(:,1)','r-1',0.8,0.8)
                arrow3(p',p'+b*R(:,2)','g-1',0.8,0.8)
                arrow3(p',p'+b*R(:,3)','b-1',0.8,0.8)
            end
        end
end