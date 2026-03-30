classdef CreateCable
    properties
        type
        tension
        indexpairs
        F_int
        K
    end
    methods
        function cable = CreateCable(indexpairs)
            cable.type = 'cable';
            cable.tension = 1e-8;
            cable.indexpairs = indexpairs;
        end
        function cable = UpdateCableForce(cable,Scene)
            Num_z = length(Scene.z);
            cable.F_int = zeros(Num_z,1);
            cable.K = zeros(Num_z);
                for i = 1:size(cable.indexpairs,2)                    
                    index1 = cable.indexpairs(1,i); index2 = cable.indexpairs(2,i);
                    % index1_ = 10; index2_ = 45;
                    p1 = Scene.a_list(4:6,index1); p2 = Scene.a_list(4:6,index2);
                    Jacobian1 = Scene.Jacobians(6*index1-2:6*index1,:);
                    Jacobian2 = Scene.Jacobians(6*index2-2:6*index2,:);
                    dp1_dz = Scene.dadz_list(6*index1-2:6*index1,:);
                    dp2_dz = Scene.dadz_list(6*index2-2:6*index2,:);
                    
                    rc = p2-p1; 
                    norm_rc = norm(rc);
                    tc = rc/norm_rc;
                    drc_dz = dp2_dz - dp1_dz;

                    
                    % 直接使用推导结果： J = (1/||v||)*I - (v*v')/||v||^3
                    % 等价于： (norm_v^2 * I - v*v') / norm_v^3
                    dtc_drc = (norm_rc^2 * eye(3) - rc * rc') / norm_rc^3;
                    dtc_dz = dtc_drc * drc_dz;

                    Force1 = Jacobian1'*tc*cable.tension; 
                    Force2 = - Jacobian2'*tc*cable.tension;

                    % Force1 = Jacobian1'*[0;0;0;tc]*cable.tension;
                    % Force2 = Jacobian2'*[0;0;0;-tc]*cable.tension;

                    cable.F_int = cable.F_int - Force1 - Force2;

                    dF1dz_ = Jacobian1'*dtc_dz*cable.tension;
                    dF2dz_ = - Jacobian2'*dtc_dz*cable.tension;


                    gr1 = Scene.gr_list(:,4*index1-3:4*index1);
                    d1 = gr1(1:3,4);
                    phi1 = Scene.a_list(1:3,index1); 
                    T1 = so3_tangent_operator(phi1); R1 = expm(vector_tilde(phi1));
                    c2 = tc*cable.tension;
                    u1 = vector_tilde(d1)*R1'*c2; u2 = c2;
                    [~, dTTc_dphi] = so3_dTc_dphi(phi1,u1);
                    dJ1Tc_da1 = [dTTc_dphi + T1'*vector_tilde(d1)*vector_tilde(R1'*u2)*T1 zeros(3);
                                zeros(3) zeros(3)];
                    da1dz = Scene.dadz_list(6*index1-5:6*index1,:);
                    dJ1Tc_dz = da1dz'*dJ1Tc_da1*da1dz;
                    dF1dz = dJ1Tc_dz + 1*dF1dz_;

                    % c = [zeros(3,1);c2];
                    % num_grad1 = cable.compute_num_gra(phi1,d1,c);

                    gr2 = Scene.gr_list(:,4*index2-3:4*index2);
                    d2 = gr2(1:3,4);
                    phi2 = Scene.a_list(1:3,index2);
                    T2 = so3_tangent_operator(phi2); R2 = expm(vector_tilde(phi2));
                    c2 = -tc*cable.tension;
                    u1 = vector_tilde(d2)*R2'*c2; u2 = c2;
                    [~, dTTc_dphi] = so3_dTc_dphi(phi2,u1);
                    dJ2Tc_da2 = [dTTc_dphi + T2'*vector_tilde(d2)*vector_tilde(R2'*u2)*T2 zeros(3);
                                zeros(3) zeros(3)];
                    da2dz = Scene.dadz_list(6*index2-5:6*index2,:);
                    dJ2Tc_dz = da2dz'*dJ2Tc_da2*da2dz;
                    dF2dz = dJ2Tc_dz + 1*dF2dz_;     

                    % c = [zeros(3,1);c2];
                    % num_grad2 = cable.compute_num_gra(phi2,d2,c);
                    %
                    cable.K = cable.K - dF1dz - dF2dz;
                end
        end
        % function num_grad = compute_num_gra(cable,phi_,d,c)
        %     Jacobian = cable.compute_Jacobian(phi_,d);
        %     JTc_ = Jacobian'*c;
        %     num_grad = zeros(6);
        %     for i = 1:3
        %         phi = phi_;
        %         phi(i) = phi_(i) + 1e-8;
        %         Jacobian = cable.compute_Jacobian(phi,d);
        %         JTc = Jacobian'*c;
        %         num_grad(:,i)=(JTc - JTc_)/1e-8;
        %     end
        % end
        % function Jacobian = compute_Jacobian(cable,phi,d)
        %     T = so3_tangent_operator(phi); R = expm(vector_tilde(phi));
        %     Jacobian = [R*T zeros(3);-R*vector_tilde(d)*T eye(3)];
        % end
    end
end

