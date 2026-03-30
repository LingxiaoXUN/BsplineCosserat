classdef Geo_NURBSrod
    properties
        Nurbs
        Num_int
        Phi_list
        dPhidx_list
        q
        a_list
        xi_list
        Length
        x_list
    end
    methods
        function Geo_rod = Geo_NURBSrod(p_node,NumNodes,Order,Num_int)
            s_list = Geo_NURBSrod.get_s_list(p_node);
            Nurbs_p = Geo_rod.fit_p(NumNodes,Order,p_node,s_list);
            qp = Nurbs_p.q;

            s_list = linspace(1e-10,1-1e-10,3*NumNodes);
            Nurbs_p = Geo_rod.get_Nurbs(Nurbs_p.NumNodes,Nurbs_p.Order,3,s_list);
            Nurbs_p.q = qp;
            a_list = Geo_NURBSrod.compute_initial_orientation(Nurbs_p);

            Nurbs_fine = Geo_rod.fit_p(NumNodes,Order,a_list,s_list);           
                  
            s_list2 = linspace(1e-10,1-1e-10,1000);
            Geo_rod.Nurbs = Geo_rod.get_Nurbs(NumNodes,Order,6,s_list2);
            % a_list_ = reshape(Geo_rod.Nurbs.N*Nurbs_fine.q, 6, []);

            Geo_rod.Num_int = Num_int;
            Geo_rod.Nurbs.q = Nurbs_fine.q;
            Geo_rod.q = Nurbs_fine.q;
            [Geo_rod.Phi_list,Geo_rod.dPhidx_list,Geo_rod.Length,Geo_rod.x_list]...
                = Geo_NURBSrod.get_Phi(Geo_rod);
            [Geo_rod.a_list, Geo_rod.xi_list] = Geo_NURBSrod.get_a_strain(Geo_rod);
        end
    end
    methods
        function Nurbs = fit_p(Geo_rod,NumNodes,Order,p_node,s_list)
            Num_p = size(p_node,2);
            if Num_p < NumNodes
                NumNodes = Num_p;
                if Order+1 > NumNodes
                    Order = NumNodes-1;
                end
            end
            Nurbs = Geo_rod.get_Nurbs(NumNodes,Order,size(p_node,1),s_list);
            Nurbs = Geo_rod.fit_nurbs(Nurbs,p_node);
        end
        function Nurbs = get_Nurbs(Geo_rod,NumNodes,Order,Num_dimension,s_list)
            Nurbs.NumNodes = NumNodes;
            Nurbs.Order = Order;
            Nurbs.s_list = s_list;
            Nurbs.NodeVector = Geo_rod.U_quasi_uniform(Nurbs);
            Nurbs.Num_dimension = Num_dimension;
            [Nurbs.N,Nurbs.Nds]= Geo_rod.BF_assemble(Nurbs);
        end
        function Geo_rod = plot_Nurbsrod(Geo_rod)
            p_list = Geo_rod.a_list(4:6,:);
            d = 0.5*norm(p_list(:,1)-p_list(:,2));
            figure
            daspect([1 1 1]);
            grid on
            hold on
            plot3(p_list(1,:),p_list(2,:),p_list(3,:));
            for i = 1:Geo_rod.Num_int+1
                Baseframevector = Geo_rod.a_list(:,i);
                Geo_NURBSrod.plotframe(Baseframevector,d)
            end
            pp = reshape(Geo_rod.q,6,length(Geo_rod.q)/6);
            for i = 1:Geo_rod.Nurbs.NumNodes
                Baseframevector = pp(:,i);
                Geo_NURBSrod.plotframe(Baseframevector,3*d)
            end
        end
        function [Nik,Nikdot] = BF_assemble(Geo_rod,Nurbs)
            n = Nurbs.NumNodes-1;
            m = Nurbs.Num_dimension;
            N = length(Nurbs.s_list);
            Nik = zeros(m*N,m*(n+1));
            Nikdot = zeros(m*N,m*(n+1));
            for j = 1 : N
                u = Nurbs.s_list(j);
                [BF,BF_dot] = Geo_rod.get_BF(Nurbs,u);
                Nik(m*j-m+1:m*j,:) = BF;
                Nikdot(m*j-m+1:m*j,:) = BF_dot;
            end
        end
    end
    methods (Static)
        function s_list = get_s_list(p_node)
            Num_p = size(p_node,2);
            s_list = zeros(1,Num_p);
            for i = 1:Num_p-1
                p2 = p_node(:,i+1);
                p1 = p_node(:,i);
                s_list(i+1) = s_list(i) + norm(p2-p1);
            end
            s_list = s_list/s_list(end);
            s_list(1) = 1e-10;
            s_list(end) = 1-1e-10;
        end
        function [a_list, xi_list] = get_a_strain(Geo_rod)
            Num_int = Geo_rod.Num_int;
            q = Geo_rod.q;
            a_list = zeros(6,Num_int+1);
            xi_list = zeros(6,Num_int+1);
            for i = 1:Num_int+1
                Phi = Geo_rod.Phi_list(6*i-5:6*i,:); 
                dPhidx = Geo_rod.dPhidx_list(6*i-5:6*i,:);
                a = Phi*q; 
                phi = a(1:3);
                T = so3_tangent_operator(phi);
                R = expm(vector_tilde(phi));
                B = [T zeros(3);
                    zeros(3) R'];
                xi = B*dPhidx*q;
                a_list(:,i) = a;
                xi_list(:,i) = xi;
            end
        end
        function Nurbs = fit_nurbs(Nurbs,a_list)
            A = a_list(:);
            N = Nurbs.N;
            Nurbs.q = (N'*N)^(-1)*N'*A; 
            Nurbs.a_list = reshape(N*Nurbs.q, Nurbs.Num_dimension, []);
        end
        function a_list = compute_initial_orientation(Nurbs)
            dpds0 = [1;0;0];
            R = eye(3);
            a_list = zeros(6,length(Nurbs.s_list));
            p_node = Nurbs.q;
            for i = 1:length(Nurbs.s_list)
                N1 = Nurbs.N(3*i-2:3*i,:);
                p1 = N1*p_node;
                Nds1 = Nurbs.Nds(3*i-2:3*i,:); 
                dpds1 = Nds1*p_node;
                axis_theta = vector_tilde(dpds0)*dpds1;
                norm_axis_theta = norm(axis_theta);
                if norm_axis_theta < 1e-10
                    axis_theta = zeros(3,1);
                else
                    axis_theta = axis_theta/norm_axis_theta;
                end
                norm_theta = acos(dpds0'*dpds1/(norm(dpds0)*norm(dpds1)));
                theta = norm_theta*axis_theta;
                theta = R'*theta;
                dR = expm(vector_tilde(theta));
                R = R*dR;
                phi = vector_inverse_tilde(logm(R));
                if i > 1
                    if phi_'*phi < 0 && norm(phi) > pi/2
                        phi = -phi;
                        phi = (2*pi-norm(phi))*phi/norm(phi);
                    end
                end
                a_list(:,i) = [phi;p1];
                dpds0 = dpds1;
                phi_ = phi;
            end
        end
        function [Phi_list_x,dPhidx_list,L,x_list] = get_Phi(Geo_rod)
            Num_int = Geo_rod.Num_int;
            Nurbs = Geo_rod.Nurbs;
            s_list = Geo_rod.Nurbs.s_list;
            q = Geo_rod.q;
            L = 0; %length
            for i = 1:length(s_list)-1
                N1 = Nurbs.N(6*i-5:6*i,:); a1 = N1*q; p1 = a1(4:6);
                j = i + 1;
                N2 = Nurbs.N(6*j-5:6*j,:); a2 = N2*q; p2 = a2(4:6);
                dl = norm(p2-p1);
                L = L + dl;
            end
            Phi_list = Nurbs.N;
            dPhids_list = Nurbs.Nds;
            Dx = L/Num_int;
            x = 0;
            k = 0;
            % s = 0;
            K = Num_int+1;

            Phi_list_x = zeros(6*K,length(q));
            dPhidx_list = zeros(6*K,length(q));
            dsdx_list = zeros(K,1);

            Phi_list_x(1:6,:) = Phi_list(1:6,:);
            dads = dPhids_list(1:6,:)*q;
            dsdx_list(1) = 1/norm(dads(4:6));
            dPhidx_list(1:6,:) = dPhids_list(1:6,:)*dsdx_list(1);
            for i = 1:length(s_list)-1
                k_ = k;
                x_ = x;
                dads_ = dads;
                dads = dPhids_list(6*i-5:6*i,:)*q;
                ds = s_list(i+1)-s_list(i);
                dx = norm(dads(4:6))*ds;
                x = x+dx;
                k = floor(x/Dx);
                % s = s+ds;
                if k>k_
                    Phi1 = Phi_list(6*i-5:6*i,:);
                    Phi2 = Phi_list(6*(i+1)-5:6*(i+1),:);

                    dPhids1 = dPhids_list(6*i-5:6*i,:);
                    dPhids2 = dPhids_list(6*(i+1)-5:6*(i+1),:);

                    dsdx1 = 1/norm(dads_(4:6));
                    dsdx2 = 1/norm(dads(4:6));

                    a1 = (x-k*Dx)/(x-x_);b1 = (k*Dx-x_)/(x-x_);

                    Phi = a1*Phi1+b1*Phi2;
                    dPhids = a1*dPhids1+b1*dPhids2;
                    dsdx = a1*dsdx1+b1*dsdx2;

                    Phi_list_x(6*(k+1)-5:6*(k+1),:) = Phi;
                    dPhidx_list(6*(k+1)-5:6*(k+1),:) = dPhids*dsdx;

                    dsdx_list(k+1) = dsdx;
                end
            end
            Phi_list_x(6*K-5:6*K,:) = Phi_list(end-5:end,:); 
            dads = dPhids_list(end-5:end,:)*q;
            dsdx_list(end) = 1/norm(dads(4:6));
            dPhidx_list(6*K-5:6*K,:) = dPhids_list(end-5:end,:)*dsdx_list(end);
            x_list = linspace(0,L,Num_int+1);
        end
        function NodeVector = U_quasi_uniform(Nurbs)
            n = Nurbs.NumNodes-1;
            k = Nurbs.Order;
            % 准均匀B样条的节点向量计算，共n+1个控制顶点，k次B样条
            NodeVector = zeros(1, n+k+2);
            piecewise = n - k + 1;       % 曲线的段数
            if piecewise == 1       % 只有一段曲线时，n = k
                for i = n+2 : n+k+2
                    NodeVector(1, i) = 1;
                end
            else
                flag = 1;       % 不止一段曲线时
                while flag ~= piecewise
                    NodeVector(1, k+1+flag) = NodeVector(1, k + flag) + 1/piecewise;
                    flag = flag + 1;
                end
                NodeVector(1, n+2 : n+k+2) = 1;
            end
        end
        function [BF,BF_dot] = get_BF(Nurbs,u)
            Vector = Nurbs.NodeVector;
            n = Nurbs.NumNodes-1;
            k = Nurbs.Order;
            m = Nurbs.Num_dimension;
            BF = zeros(m,(n+1));
            BF_dot = zeros(m,(n+1));
            for i = 0 : 1 : n
                BF(:,m*(i+1)-m+1:m*(i+1)) = BaseFunction(i, k , u, Vector)*eye(m);
                BF_dot(:,m*(i+1)-m+1:m*(i+1)) = BFdot(i, k , u, Vector)*eye(m);
            end
        end
        % function Nikdot = BFdot_assemble(Nurbs)
        %     Vector = Nurbs.NodeVector;
        %     n = Nurbs.NumNodes-1;
        %     k = Nurbs.Order;
        %     m = Nurbs.Num_dimension;
        %     Nikdot = zeros(m*(Nurbs.Num_int+1),(n+1));
        %     for j = 1 : Nurbs.Num_int+1
        %         u = Nurbs.s_list(j);
        %         for i = 0 : 1 : n
        %             Nikdot(m*j-m+1:m*j,m*(i+1)-m+1:m*(i+1)) = BFdot(i, k , u, Vector)*eye(m);
        %         end
        %     end
        % end
        function plotframe(Baseframevector,b)
            phi = Baseframevector(1:3);
            R = expm(vector_tilde(phi));
            p = Baseframevector(4:6);
            arrow3(p',p'+b*R(:,1)','r-1',0.01,0.01)
            arrow3(p',p'+b*R(:,2)','g-1',0.01,0.01)
            arrow3(p',p'+b*R(:,3)','b-1',0.01,0.01)
        end
        % function Nikddot = BFddot_assemble(Nurbs)
        %     Vector = Nurbs.NodeVector;
        %     n = Nurbs.NumNodes-1;
        %     k = Nurbs.Order;
        %     m = Nurbs.Num_dimension;
        %     Nikddot = zeros(m*1001,m*(n+1));
        %     for j = 1 : length(U)
        %         u = U(j);
        %         for i = 0 : 1 : n
        %             Nikddot(m*j-m+1:m*j,m*(i+1)-m+1:m*(i+1)) = BFddot(i, k , u, Vector)*eye(m);
        %         end
        %     end
        % end
    end
end