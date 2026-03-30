classdef CreateRod2
    properties
        type
        Length          % length of element
        Material
        Radius
        z
        zdot
        g_list
        a_list
        gr_list
        Num_element
        Num_int
        Elements
        baseframe
        Baseframevector
        F_int
        F_diss
        K_global
        D
        M
        C
        TV
        G
        dCdz
        dCdzdot
        F_gra
        J_global
        dadq
        dadz
        Nurbsrod
    end
    methods
        function Rod = CreateRod2(rodtype,Nurbsrod)
            Rod.type = rodtype;
            Rod.Nurbsrod = Nurbsrod;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%default%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            Material.crossection = 'circle';
            Material.E = 1000e3;
            Material.mu = 100;                            %  Shear viscosity modulus
            Material.Poi = 0.45;                              % [-]    Poisson
            Material.ro = 10;                           % [kg/m^3]
            Material.color = [0.12, 0.56, 1];
            Rod.Material = Material;
            Rod.Length = Nurbsrod.Length;
            Rod.Radius = [0.02 0.02];
            Rod.Baseframevector = [0;0;0;0;0;0];
            Rod.Num_element = 1;
            Rod.Num_int = Nurbsrod.Num_int;
            Rod.TV = 0;
            Rod.G = zeros(6,1);
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            phi = Rod.Baseframevector(1:3);
            R = expm(vector_tilde(phi));
            p = Rod.Baseframevector(4:6);
            baseframe = [R,p;zeros(1,3) 1];
            Rod.baseframe = baseframe;
            Rod = Rod.CreateAllElements();
            Rod = Rod.GetsomeMatrix();
        end
        function Rod = Updatepara(Rod)
            phi = Rod.Baseframevector(1:3);
            R = expm(vector_tilde(phi));
            p = Rod.Baseframevector(4:6);
            Rod.baseframe = [R,p;zeros(1,3) 1];
            Rod = Rod.CreateAllElements();
            Rod = Rod.GetsomeMatrix();
        end
        function Rod = CreateAllElements(Rod)
            Localbaseframe = Rod.baseframe;
            orientation = Localbaseframe(1:3,1:3);
            k = 1; 
            l = Rod.Length/Rod.Num_element;
            a = Rod.Nurbsrod.Nurbs.NumNodes;
            b = Rod.Nurbsrod.Nurbs.Num_dimension;
            for i=1:Rod.Num_element
                element = ['element' num2str(i)]; 
                Rod.Elements.(element) = CreateElement3(Rod.Nurbsrod);
                translation = [l;0;0];
                Localbaseframe(1:3,4) =  Localbaseframe(1:3,4)+orientation*translation;
                q(k:k+a*b-1,1) = Rod.Elements.(element).q;
                qdot(k:k+a*b-1,1) = Rod.Elements.(element).qdot;
                k = k+a*b-6;
            end
            Rod.z = q;
            Rod.zdot = qdot;
        end
        function Rod = GetsomeMatrix(Rod)
            E         = Rod.Material.E;                      %   [1000Pa] Young modulus                         %   Young modulus
            mu        = Rod.Material.mu;                            %  Shear viscosity modulus
            Poi       = Rod.Material.Poi;                              % [-]    Poisson
            Gs        = E/(2*(1+Poi));                  % [Pa]   Shearing modulus
            ro_arm    = Rod.Material.ro;                           % [kg/mm^3]
            section   = Rod.Material.crossection;
            if strcmp(section, 'circle')
                R_base        = Rod.Radius(1);                          % [mm] Radius of the front circle
                R_end         = Rod.Radius(2);                         % [mm] Radius of the end circle
                L_total = Rod.Length;
                X = linspace(0,Rod.Length,Rod.Num_int+1);
                R         = (L_total-X)/L_total*R_base+X/L_total*R_end;   % [cm] Radius of the circle
                A         = pi*R.^2;                         % [cm^2] Cross-section area
                Js        = pi*R.^4/4;                       % [cm^4] The second moment of the area
                I         = pi*R.^4/2;

                Rod.Material.R_list = R;
                Rod.Material.Eps_total=zeros(6,6*length(R));
                Rod.Material.Ips_total=zeros(6,6*length(R));
                Rod.Material.m_total=zeros(6,6*length(R));

                for i=1:Rod.Num_int+1
                    Rod.Material.Eps_total(:,6*i-5:6*i) = diag([1*Gs*I(i) 1*E*Js(i) 1*E*Js(i) 1*E*A(i) 1*Gs*A(i) 1*Gs*A(i)]);% stifness matrix
                    Rod.Material.Ips_total(:,6*i-5:6*i) = mu*diag([I(i) 3*Js(i) 3*Js(i) 1*A(i) 1*A(i) 1*A(i)]);   % viscosity matrix
                    Rod.Material.m_total  (:,6*i-5:6*i) = ro_arm*diag([I(i) Js(i) Js(i) A(i) A(i) A(i)]);     % screw inertia matrix
                end
            elseif strcmp(section, 'rectangle')
                rectangle = Rod.Material.rectangle;
                h = rectangle(1); b = rectangle(2);
                A         = h*b;                         % [cm^2] Cross-section area
                Iy         = (b*h^3)/12;
                Iz         = (h*b^3)/12;
                Ix         = Iy + Iz;

                Rod.Material.Eps_total=zeros(6,6*(Rod.Num_int+1));
                Rod.Material.Ips_total=zeros(6,6*(Rod.Num_int+1));
                Rod.Material.m_total=zeros(6,6*(Rod.Num_int+1));

                for i=1:Rod.Num_int+1
                    Rod.Material.Eps_total(:,6*i-5:6*i) = diag([1*Gs*Ix 1*E*Iy 1*E*Iz 1*E*A 1*Gs*A 1*Gs*A]);% stifness matrix
                    Rod.Material.Ips_total(:,6*i-5:6*i) = mu*diag([Ix 3*Iy 3*Iz 1*A 1*A 1*A]);   % viscosity matrix
                    Rod.Material.m_total  (:,6*i-5:6*i) = ro_arm*diag([Ix Iy Iz A A A]);     % screw inertia matrix
                end
            end
        end

        function Rod = UpdateObj(Rod)
            z_rod = Rod.z;
            zdot_rod = Rod.zdot;
            a = Rod.Nurbsrod.Nurbs.NumNodes;
            b = Rod.Nurbsrod.Nurbs.Num_dimension;
            e = Rod.Num_element;
            d = Rod.Num_int/e+1;
            q_rod = z_rod(1:e*a*b-(e-1)*b);
            qdot_rod = zdot_rod(1:e*a*b-(e-1)*b);
            k = 1; k3 = 1; k4 = 1; k5 = 1;
            Rod.F_int = zeros(e*a*b-(e-1)*b,1);
            Rod.F_diss = zeros(e*a*b-(e-1)*b,1);
            Rod.C = zeros(e*a*b-(e-1)*b,1);
            Rod.F_gra = zeros(e*a*b-(e-1)*b,6);
            Rod.K_global = zeros(e*a*b-(e-1)*b);
            Rod.D = zeros(e*a*b-(e-1)*b);
            Rod.M = zeros(e*a*b-(e-1)*b);
            Rod.dCdz = zeros(e*a*b-(e-1)*b);
            Rod.dCdzdot = zeros(e*a*b-(e-1)*b);
            %%update elements and assemble matrix
            for i=1:Rod.Num_element
                q_ele = q_rod(k:k+a*b-1);
                qdot_ele = qdot_rod(k:k+a*b-1);
                element = ['element' num2str(i)];
                Eps_total = Rod.Material.Eps_total;
                Ips_total = Rod.Material.Ips_total;
                m_total = Rod.Material.m_total;
                Rod.Elements.(element).Eps_total = Eps_total(:,k3:k3+6*d-1);
                Rod.Elements.(element).Ips_total = Ips_total(:,k3:k3+6*d-1);
                Rod.Elements.(element).m_total = m_total(:,k3:k3+6*d-1);
                Rod.Elements.(element) = Rod.Elements.(element).UpdateElement...
                    (q_ele,qdot_ele);
                F_int_element = Rod.Elements.(element).F_int_element;
                Rod.F_int(k:k+a*b-1) = Rod.F_int(k:k+a*b-1)+F_int_element(1:a*b);

                F_diss_element = Rod.Elements.(element).F_diss_element;
                Rod.F_diss(k:k+a*b-1) = Rod.F_diss(k:k+a*b-1)+F_diss_element(1:a*b);

                C_element = Rod.Elements.(element).C_element;
                Rod.C(k:k+a*b-1) = Rod.C(k:k+a*b-1)+C_element(1:a*b);

                F_gra_element = Rod.Elements.(element).F_gra_element;
                Rod.F_gra(k:k+a*b-1,:) = Rod.F_gra(k:k+a*b-1,:)+F_gra_element(1:a*b,:);

                K_element = Rod.Elements.(element).K_element;
                Rod.K_global(k:k+a*b-1,k:k+a*b-1) = Rod.K_global(k:k+a*b-1,k:k+a*b-1)+K_element(1:a*b,1:a*b);

                D_element = Rod.Elements.(element).D_element;
                Rod.D(k:k+a*b-1,k:k+a*b-1) = Rod.D(k:k+a*b-1,k:k+a*b-1)+D_element(1:a*b,1:a*b);

                M_element = Rod.Elements.(element).M_element;
                Rod.M(k:k+a*b-1,k:k+a*b-1) = Rod.M(k:k+a*b-1,k:k+a*b-1)+M_element(1:a*b,1:a*b);

                dCdq_element = Rod.Elements.(element).dCdq_element;
                Rod.dCdz(k:k+a*b-1,k:k+a*b-1) = Rod.dCdz(k:k+a*b-1,k:k+a*b-1)+dCdq_element(1:a*b,1:a*b);

                dCdqdot_element = Rod.Elements.(element).dCdqdot_element;
                Rod.dCdzdot(k:k+a*b-1,k:k+a*b-1) = Rod.dCdzdot(k:k+a*b-1,k:k+a*b-1)+dCdqdot_element(1:a*b,1:a*b);

                Rod.g_list(:,k4:k4+4*d-1) = Rod.Elements.(element).g_list;
                Rod.a_list(:,k5:k5+d-1) = Rod.Elements.(element).a_list;
                Rod.gr_list(:,k4:k4+4*d-1) = Rod.Elements.(element).gr_list;

                J_global_list_ele = Rod.Elements.(element).J_global_list; 
                Rod.J_global(k3:k3+6*d-1,k:k+a*b-1) = J_global_list_ele;

                dadq_list_ele = Rod.Elements.(element).dadq_list;
                Rod.dadq(k3:k3+6*d-1,k:k+a*b-1) = dadq_list_ele;

                k = k+a*b-6; k3 = k3+6*d-6; k4 = k4+4*d-4; k5 = k5+d-1;
            end
            Rod.dadz = Rod.dadq;
            Rod.Baseframevector = Rod.a_list(:,1);
        end
    end
end