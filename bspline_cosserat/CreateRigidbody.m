classdef CreateRigidbody
    properties
        type
        z
        zdot
        zddot
        vertices
        faces
        a_list
        gr_list
        J_global
        dadz
        M
        C
        D
        dCdz
        dCdzdot
        K_global
        F_int
        F_diss
        F_gra
        Num_int
        Baseframevector
        TV
        G
    end
    methods
        function Rigidbody = CreateRigidbody(Baseframevector,vertices)
            Rigidbody.type = 'rigidbody';
            Rigidbody.z = Baseframevector;
            Rigidbody.zdot = 0*Baseframevector;
            Rigidbody.zddot = 0*Baseframevector;
            Rigidbody.Baseframevector = Baseframevector;
            Rigidbody.vertices = vertices;
            Rigidbody.Num_int = size(Rigidbody.vertices,2)-1;
            Rigidbody.a_list = zeros(6,Rigidbody.Num_int+1);
            Rigidbody.gr_list = zeros(4,4*(Rigidbody.Num_int+1));
            Rigidbody.M = zeros(6);
            Rigidbody.M = 1e-5*eye(6);
            Rigidbody.C = zeros(6,1);
            Rigidbody.dCdz = zeros(6);
            Rigidbody.dCdzdot = zeros(6);
            Rigidbody.K_global = zeros(6);
            Rigidbody.D = zeros(6);
            Rigidbody.F_int = zeros(6,1);
            Rigidbody.F_diss = zeros(6,1);
            Rigidbody.F_gra = zeros(6);
            Rigidbody.TV = 0;
            Rigidbody.G = 0;
            if length(vertices) > 3
                Rigidbody.faces = convhulln(vertices');
            end
            Rigidbody = Rigidbody.UpdateObj();
        end
        function Rigidbody = UpdateObj(Rigidbody)
            phi = Rigidbody.z(1:3);
            R = expm(vector_tilde(phi));
            Rigidbody.a_list(1:3,:) = repmat(phi,1,Rigidbody.Num_int+1);
            Rigidbody.a_list(4:6,:) = R*Rigidbody.vertices+Rigidbody.z(4:6);
            T = so3_tangent_operator(phi);
            for i = 1:Rigidbody.Num_int+1
                Rigidbody.gr_list(:,4*i-3:4*i) = [eye(3),Rigidbody.vertices(:,i);zeros(1,3),1];
                Rigidbody.J_global(6*i-5:6*i,:) = ...
                    [R*T zeros(3);-R*vector_tilde(Rigidbody.vertices(:,i))*T eye(3)];
                Rigidbody.dadz(6*i-5:6*i,:) = ...
                    [eye(3) zeros(3);-R*vector_tilde(Rigidbody.vertices(:,i))*T eye(3)];
            end
            Rigidbody.Baseframevector = Rigidbody.z;
        end
    end
    % methods (Static)
    %     function Jso3 =  Jso3_matrix(~,phi)
    %         q_ = norm(phi);
    %         if q_<1e-10
    %             Jso3 = eye(3);
    %         else
    %             a = phi/q_;
    %             Jso3 = sin(q_)/q_*eye(3)+(1-sin(q_)/q_)*(a*a')+(1-cos(q_))/q_*vector_tilde(a);
    %         end
    %     end
    % end
end