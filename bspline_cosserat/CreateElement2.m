classdef CreateElement2
    properties
        Length          % length of element
        q
        q0
        qdot
        dxidq_list
        g_list
        gr_list
        a_list
        xi_list
        baseframe
        Eps_total
        Ips_total
        m_total
        F_int_element
        F_diss_element
        C_element
        dCdq_element
        dCdqdot_element
        K_element
        D_element
        M_element
        F_gra_element
        TV_element
        G_element
        J_global_list
        xi0
        dadq_list
        Num_int
        Phi_prepare
    end

    methods
        function element = CreateElement2(baseframe,Length,NurbsSetting,xi0,Num_int)
            % 构造函数初始化
            element.Length = Length;
            element.baseframe = baseframe;
            element.Num_int = Num_int;
            Nurbs = NurbsPreparation(NurbsSetting);

            orientation = baseframe(1:3,1:3);
            n = Nurbs.NumNodes;
            t = linspace(0,Length,n);
            x = t;
            y = 0*t;
            z = 0*t;
            phitilde = logm(orientation);
            phi = zeros(3,1);
            phi(1) = phitilde(3,2);
            phi(2) = phitilde(1,3);
            phi(3) = phitilde(2,1);
            P = [x;y;z];
            P = orientation*P+baseframe(1:3,4);
            q = zeros(6*(n),1);
            qdot = zeros(6*(n),1);
            for w = 1:n
                q(6*w-5:6*w-3,1) = phi;
                q(6*w-2:6*w,1) = P(:,w);
            end
            
            [Phi_list_x,dPhidx_list_x,dsdx_list] = element.get_Phi(Length,Num_int,Nurbs,q);
            element.Phi_prepare.Phi_list_x= Phi_list_x;
            element.Phi_prepare.dPhidx_list_x= dPhidx_list_x;
            element.Phi_prepare.dsdx_list= dsdx_list;
            element.xi0 = xi0;
            element.q = q;
            element.qdot = qdot;
            element.q0 = q;
            element.dxidq_list = zeros(6,length(q));
            element.J_global_list = zeros(6,length(q));
            element.g_list = zeros(4,4*(Num_int+1));
            element.gr_list = zeros(4,4*(Num_int+1));
            element.a_list = zeros(6,Num_int+1);
            element.xi_list = zeros(6,Num_int+1);
        end

        function element = UpdateElement(element,q,q0,qdot)
            N = element.Num_int;
            element.q = q;
            element.q0 = q0;
            dx = element.Length/N;
            Phi_list_x = element.Phi_prepare.Phi_list_x;
            dPhidx_list_x = element.Phi_prepare.dPhidx_list_x;
            % dsdx = 1/element.Length;
            x = 0;
            for i = 1:N+1 
                % s = x*dsdx;
                % [Phi,dPhids] = element.get_Phi(s,Nurbs);
                Phi = Phi_list_x(6*i-5:6*i,:);
                dPhidx = dPhidx_list_x(6*i-5:6*i,:);
                % dsdx = 1/element.Length;
                Eps = element.Eps_total(:,6*i-5:6*i);
                Ips = element.Ips_total(:,6*i-5:6*i);
                m = element.m_total(:,6*i-5:6*i);
                result = CreateElement2.compute_matrix(q, q0, qdot,Phi, dPhidx, Eps, Ips, m);
                F_int = result.F_int;
                K_int = result.K_int;
                F_diss = result.F_diss;
                D = result.D;
                M = result.M;
                C = result.C;
                dCdq = result.dCdq;
                dCdqdot = result.dCdqdot;
                F_gra = result.F_gra;
                TV = result.TV;
                G = result.G;
                
                if i==1
                    element.F_int_element = 0*F_int;
                    element.K_element = 0*K_int;
                    element.F_diss_element = 0*F_diss;
                    element.D_element = 0*D;
                    element.M_element = 0*M;
                    element.C_element = 0*C;
                    element.dCdq_element = 0*dCdq;
                    element.dCdqdot_element = 0*dCdqdot;
                    element.F_gra_element = 0*F_gra;
                    element.TV_element = 0*TV;
                    element.G_element = 0*G;
                else
                    element.F_int_element = element.F_int_element+(F_int_+F_int)*dx/2;
                    element.K_element = element.K_element+(K_int_+K_int)*dx/2;
                    element.F_diss_element = element.F_diss_element+(F_diss_+F_diss)*dx/2;
                    element.D_element = element.D_element+(D_+D)*dx/2;
                    element.M_element = element.M_element+(M_+M)*dx/2;
                    element.C_element = element.C_element+(C_+C)*dx/2;
                    element.dCdq_element = element.dCdq_element+(dCdq_+dCdq)*dx/2;
                    element.dCdqdot_element = element.dCdqdot_element+(dCdqdot_+dCdqdot)*dx/2;
                    element.F_gra_element = element.F_gra_element+(F_gra_+F_gra)*dx/2;
                    element.TV_element = element.TV_element+(TV_+TV)*dx/2;
                    element.G_element = element.G_element+(G_+G)*dx/2;
                end
                F_int_ = F_int;
                K_int_ = K_int;
                F_diss_ = F_diss;
                D_ = D;
                M_ = M;
                C_ = C;
                dCdq_ = dCdq;
                dCdqdot_ = dCdqdot;
                F_gra_ = F_gra;
                TV_ = TV;
                G_ = G;

                element.dadq_list(6*i-5:6*i,:) = result.dadq;
                element.a_list(:,i) = result.a;
                element.g_list(:,4*i-3:4*i) = [result.R,result.a(4:6);zeros(1,3),1];
                element.gr_list(:,4*i-3:4*i) = eye(4);
                element.xi_list(:,i) = result.xi;
                element.dxidq_list(6*i-5:6*i,:) = result.dxidq;
                element.J_global_list(6*i-5:6*i,:) = result.J_global;
                x = x+dx;
            end
        end
    end
    methods (Static)
        function [Phi_list_x,dPhidx_list_x,dsdx_list] = get_Phi(L,Num_int,Nurbs,q)
            Phi_list = Nurbs.N;
            dPhids_list = Nurbs.Nds;
            ds = Nurbs.ds;
            Dx = L/Num_int;
            x = 0;
            k = 0;
            s = 0;
            K = Num_int+1;

            Phi_list_x = zeros(6*K,length(q));
            dPhidx_list_x = zeros(6*K,length(q));
            dsdx_list = zeros(K,1);
           
            Phi_list_x(1:6,:) = Phi_list(1:6,:);        
            dads = dPhids_list(1:6,:)*q;
            dsdx_list(1) = 1/norm(dads(4:6));
            dPhidx_list_x(1:6,:) = dPhids_list(1:6,:)*dsdx_list(1);
            for i = 1:Nurbs.Num_int-1
                k_ = k;
                x_ = x;
                dads_ = dads;
                dads = dPhids_list(6*i-5:6*i,:)*q;
                dx = norm(dads(4:6))*ds;
                x = x+dx;
                k = floor(x/Dx);
                s = s+ds;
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
                    dPhidx_list_x(6*(k+1)-5:6*(k+1),:) = dPhids*dsdx;
                    
                    dsdx_list(k+1) = dsdx;
                end
            end
            Phi_list_x(6*K-5:6*K,:) = Phi_list(end-5:end,:);          
            dads = dPhids_list(end-5:end,:)*q;
            dsdx_list(end) = 1/norm(dads(4:6));
            dPhidx_list_x(6*K-5:6*K,:) = dPhids_list(end-5:end,:)*dsdx_list(end);
        end
       
        function result = compute_matrix(q, q0, qdot, Phi, dPhidx, Eps, Ips, m)
            a = Phi*q;
            a0 = Phi*q0;
            result.a = a;
            % dPhidx = dPhids*dsdx;
            dadx = dPhidx*q;
            dadx0 = dPhidx*q0;
            dadt = Phi*qdot;
            %%%%%%%%%%%%%%%%%%%%
            phi = a(1:3);
            phi0 = a0(1:3);
            T = so3_tangent_operator(phi);
            R = expm(vector_tilde(phi));
            result.R = R;
            B = [T zeros(3);
                zeros(3) R'];

            T0 = so3_tangent_operator(phi0);
            R0 = expm(vector_tilde(phi0));
            B0 = [T0 zeros(3);
                zeros(3) R0'];

            J = B*Phi;
            xi = B*dadx;
            result.xi = xi;
            xi00 = B0*dadx0;
            result.xi00 = xi00;
            dphi_dx = dadx(1:3);
            dphi_dt = dadt(1:3);
            dT_dx = so3_tangent_operator_dot(phi, dphi_dx);
            dR_dx = R*vector_tilde(T*dphi_dx);
            dT_dt = so3_tangent_operator_dot(phi, dphi_dt);
            dR_dt = R*vector_tilde(T*dphi_dt);
            dBdx = [dT_dx zeros(3);zeros(3) dR_dx'];
            dBdt = [dT_dt zeros(3);zeros(3) dR_dt'];
            dJdx = dBdx*Phi + B*dPhidx;
            dJdt = dBdt*Phi;
            result.dJdx = dJdx;
            dxidq = so3_dBc_da(phi, dadx)*Phi + B*dPhidx;
            result.dxidq = dxidq;
            %%%%%%%%%%%%%%%%%%% comput F_int and dF_int/dq %%%%%%%%%%%%%%%%%%%%
            u1 = Eps*( xi - xi00 );
            u2 = matrix_adj(xi)'*u1;
            result.u1 = u1;
            dJprimeTc_dq = so3_dJprimeTc_dq(Phi, dPhidx, phi, dphi_dx, u1);
            dJTc_dq = so3_dJTc_dq(Phi, phi, u2);

            syu1 = [vector_tilde(u1(1:3)) vector_tilde(u1(4:6));
                    vector_tilde(u1(4:6))  zeros(3)];

            Kn = 1*dJprimeTc_dq + 1*dJTc_dq + 1*J'*syu1*dxidq;
            
            result.J_global = [R*T zeros(3);zeros(3) eye(3)]*Phi;

            result.dadq = Phi;

            result.F_int = dxidq'*Eps*( xi - xi00 );
            K_int1 = dxidq'*Eps*dxidq;
            result.K_int = K_int1 + 0*Kn;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%% comput F_diss and D %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % y1 = B*dPhidx;
            % result.D = dxidq'*Ips*y1;
            result.D = Phi'*Ips*Phi;
            result.F_diss = Phi'*Ips*Phi*qdot;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%%% comput M %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            M = J'*m*J;
            result.M = M;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%%%% comput C %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            eta = J*qdot;
            adeta = matrix_adj(eta);
            u1 = m*dJdt*qdot; u2 = qdot; u3 = m*J*qdot; u4 = adeta'*u3;
            C = J'*u1 - J'*u4;
            syu3 = [vector_tilde(u3(1:3)) vector_tilde(u3(4:6));
                    vector_tilde(u3(4:6))  zeros(3)];
            dJdotc_dq = so3_dJdotc_dq(Phi, phi, dphi_dt, u2);
            dJu2_dq = so3_dJc_dq(Phi, phi, u2);
            dCdq = so3_dJTc_dq(Phi, phi, u1) + ...
                   J'*m*dJdotc_dq - so3_dJTc_dq(Phi, phi, u4) - ...
                   J'*(syu3 + adeta'*m)*dJu2_dq;
            dCdqdot = J'*(m*dJdt - adeta'*m*J + m*dJu2_dq - syu3*J);

            % C = zeros(length(q),1);
            % dCdq = zeros(length(q));
            % dCdqdot = zeros(length(q));
            result.C = C;
            result.dCdq = dCdq;
            result.dCdqdot = dCdqdot;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%% comput gravity %%%%%%%%%%%%%%%%%%%%%%%%%%
            F_gra = result.J_global'*m;
            result.F_gra = F_gra;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%%%%%%%%%%%%%%%%%%%%%%%% comput energy%%%%%%%%%%%%%%%%%%%%%%%%%%
            if norm(xi - xi00)<1e-3
                TV = 0.5*(eta'*m*eta);
            else
                TV = 0.5*(eta'*m*eta+(xi - xi00)'*Eps*(xi - xi00));
            end
            G = m*a;
            result.TV = TV;
            result.G = G;
        end
    end
end