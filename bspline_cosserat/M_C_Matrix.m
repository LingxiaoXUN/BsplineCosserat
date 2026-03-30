%%input: q qdot J_red Jdot_red
function [M,C]=M_C_Matrix

global gv
m_total = gv.m_total;
Jd_eta = gv.Jd_eta;
J_eta = gv.J_eta;
eta = gv.eta;
X = gv.X;

n = length(X);

for i = 1:n
    x = X(i);      
    m = m_total(:,6*i-5:6*i);
    etas = eta(:,i);   
    % J_xis = J_xi(6*i-5:6*i,:);
    % Jqdots = Jqdot(6*i-5:6*i,:);
    J_etas = J_eta(6*i-5:6*i,:);
    Jd_etas = Jd_eta(6*i-5:6*i,:);
    % Jd_xis = Jd_xi(6*i-5:6*i,:);
    % pxi_pqs = pxi_pq(6*i-5:6*i,:);

    M = J_etas'*m*J_etas;
    adjeta= matrix_adj(etas);
    C = J_etas'*m*Jd_etas-J_etas'*adjeta'*m*J_etas;

    if i==1
       M_int = 0*M; 
       C_int = 0*C;
    else
       dx = x-x_;
       M_int = M_int+(M_+M)*dx/2; 
       C_int = C_int+(C_+C)*dx/2; 
    end
    M_ = M;
    C_ = C;
    x_ = x;
end
M = M_int;
C = C_int;
end
       
    