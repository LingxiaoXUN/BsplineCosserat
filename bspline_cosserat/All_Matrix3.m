%%input: q qdot J_red Jdot_red

function [M,C,G]=All_Matrix3

global gv
m_total     = gv.m_total;       %     m =   ro_arm*diag([I J J A A A]); % mass matrix of the disc
X           = gv.X;       %     X =   linspace(0,L,num_disc)
eta         = gv.eta;
g           = gv.g;
% J_red       = gv.J_red;
% Jdot_red    = gv.Jdot_red;
J_red       = gv.J_eta;
Jdot_red    = gv.Jd_eta;
n = length(X);

for i = 1:n
    x = X(i);
    etas = eta(:,i);
  
    m = m_total(:,6*i-5:6*i); 
 
    Sr = J_red(6*i-5:6*i,:);
    M = Sr'*m*Sr;

    adjq_s=matrix_coadj(etas);  
    Srdot = Jdot_red(6*i-5:6*i,:);
    C = Sr'*m*Srdot+1*Sr'*adjq_s*m*Sr;
         
    Adgn = matrix_Adjoint(inv(g(1:4,4*i-3:4*i)));
    
    G = Sr'*m*Adgn;   

    if i==1
       M_int = 0*M;
       C_int = 0*C;
       G_int = 0*G;
    else
       dx = x-x_;
       M_int = M_int+(M_+M)*dx/2;
       C_int = C_int+(C_+C)*dx/2;  
       G_int = G_int+(G_+G)*dx/2; 
    end
    M_ = M;
    C_ = C;
    G_ = G;
    x_ = x;
end
M = M_int;
C = C_int;
G = G_int;
end
       
    