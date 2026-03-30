%%input: q qdot J_red Jdot_red
function [K,D,K0,G]=K_D_Matrix

global gv
Eps_total   = gv.Eps_total;
Ips_total   = gv.Ips_total;
m_total = gv.m_total;
J_xi = gv.J_xi;
% Jqdot = gv.Jqdot;
J_eta_g = gv.J_eta_g;
% Jd_xi = gv.Jd_xi;
pxi_pq = gv.pxi_pq;
X = gv.X;
% xi = gv.xi;
xi0 = [0;0;0;1;0;0];

n = length(X);

for i = 1:n
    x = X(i);
    % xis = xi(:,i);
      
    Eps = Eps_total(:,6*i-5:6*i); 
    Ips = Ips_total(:,6*i-5:6*i);
    m = m_total(:,6*i-5:6*i);
        
    J_xis = J_xi(6*i-5:6*i,:);
    % Jqdots = Jqdot(6*i-5:6*i,:);
    J_etas = J_eta_g(6*i-5:6*i,:);
    % Jd_xis = Jd_xi(6*i-5:6*i,:);
    pxi_pqs = pxi_pq(6*i-5:6*i,:);
    % adxi = matrix_adj(xis);
    
    % K = J_etas'*(-Eps*Jd_xis+adxi'*Eps*J_xis);    
    % D = J_etas'*(-Ips*Jd_xis+adxi'*Ips*J_xis);  
    % 
    % K0 = J_etas'*adxi'*Eps*xi0; 

    K = pxi_pqs'*Eps*J_xis;
    D = pxi_pqs'*Ips*J_xis;
    K0 = pxi_pqs'*Eps*xi0; 
    G = J_etas'*m*(gv.Gra);

    if i==1
       K_int = 0*K; 
       D_int = 0*D;
       K0_int = 0*K0;
       G_int = 0*G;
    else
       dx = x-x_;
       K_int = K_int+(K_+K)*dx/2; 
       D_int = D_int+(D_+D)*dx/2; 
       K0_int = K0_int+(K0_+K0)*dx/2; 
       G_int = G_int+(G_+G)*dx/2; 
    end
    K_ = K;
    D_ = D;
    G_ = G;
    K0_ = K0;
    x_ = x;
end
K = K_int;
D = D_int;
G = G_int;
K0 = K0_int;
end
       
    