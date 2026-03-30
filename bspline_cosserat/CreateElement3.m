classdef CreateElement3
    properties
        Length          % length of element
        q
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
        J_global_list
        xi0
        dadq_list
        Num_int
        Nurbsrod
    end

    methods
        function element = CreateElement3(Nurbsrod)
            % 构造函数初始化
            % element.baseframe = baseframe;
            element.Num_int = Nurbsrod.Num_int;
            element.Nurbsrod = Nurbsrod;

            % orientation = baseframe(1:3,1:3);
            % n = Nurbsrod.NumNodes;
            % P = orientation*P+baseframe(1:3,4);
            
            element.xi0 = Nurbsrod.xi_list;
            element.q = Nurbsrod.q;
            element.qdot = 0*Nurbsrod.q;
            element.dxidq_list = zeros(6,length(element.q));
            element.J_global_list = zeros(6,length(element.q));
            element.g_list = zeros(4,4*(element.Num_int+1));
            element.gr_list = zeros(4,4*(element.Num_int+1));
            element.a_list = zeros(6,element.Num_int+1);
            element.xi_list = zeros(6,element.Num_int+1);
        end

        function element = UpdateElement(element,q,qdot)
            N = element.Nurbsrod.Num_int;
            element.q = q;
            x_list = element.Nurbsrod.x_list;
            % dsdx = 1/element.Length;
            for i = 1:N+1 
                % s = x*dsdx;
                % [Phi,dPhids] = element.get_Phi(s,Nurbs);
                Phi = element.Nurbsrod.Phi_list(6*i-5:6*i,:);
                dPhidx = element.Nurbsrod.dPhidx_list(6*i-5:6*i,:);
                % dsdx = 1/element.Length;
                Eps = element.Eps_total(:,6*i-5:6*i);
                Ips = element.Ips_total(:,6*i-5:6*i);
                m = element.m_total(:,6*i-5:6*i);
                xi00 = element.xi0(:,i);
                result = CreateElement3.compute_matrix(q, qdot,Phi, dPhidx, Eps, Ips, m, xi00);
                F_int = result.F_int;
                K_int = result.K_int;
                F_diss = result.F_diss;
                D = result.D;
                M = result.M;
                C = result.C;
                dCdq = result.dCdq;
                dCdqdot = result.dCdqdot;
                F_gra = result.F_gra;
                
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
                else
                    dx = x_list(i)-x_list(i-1);
                    element.F_int_element = element.F_int_element+(F_int_+F_int)*dx/2;
                    element.K_element = element.K_element+(K_int_+K_int)*dx/2;
                    element.F_diss_element = element.F_diss_element+(F_diss_+F_diss)*dx/2;
                    element.D_element = element.D_element+(D_+D)*dx/2;
                    element.M_element = element.M_element+(M_+M)*dx/2;
                    element.C_element = element.C_element+(C_+C)*dx/2;
                    element.dCdq_element = element.dCdq_element+(dCdq_+dCdq)*dx/2;
                    element.dCdqdot_element = element.dCdqdot_element+(dCdqdot_+dCdqdot)*dx/2;
                    element.F_gra_element = element.F_gra_element+(F_gra_+F_gra)*dx/2;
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

                element.dadq_list(6*i-5:6*i,:) = result.dadq;
                element.a_list(:,i) = result.a;
                element.g_list(:,4*i-3:4*i) = [result.R,result.a(4:6);zeros(1,3),1];
                element.gr_list(:,4*i-3:4*i) = eye(4);
                element.xi_list(:,i) = result.xi;
                element.dxidq_list(6*i-5:6*i,:) = result.dxidq;
                element.J_global_list(6*i-5:6*i,:) = result.J_global;
            end
        end
    end
    methods (Static)
        function result = compute_matrix(q, qdot, Phi, dPhidx, Eps, Ips, m, xi00)
            a = Phi*q;
            result.a = a;
            dadx = dPhidx*q;
            dadt = Phi*qdot;
            %%%%%%%%%%%%%%%%%%%%
            phi = a(1:3);
            T = so3_tangent_operator(phi);
            R = expm(vector_tilde(phi));
            result.R = R;
            B = [T zeros(3);
                zeros(3) R'];
            J = B*Phi;
            xi = B*dadx;
            result.xi = xi;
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
            result.K_int = K_int1 + Kn;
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
        end
    end
end