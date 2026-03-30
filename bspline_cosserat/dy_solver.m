function [q,qdt,lambda] = dy_solver(q_,qdt_,lambda)
global gv
q = q_;
qdt = qdt_;
z = [qdt;lambda];
GetJacobian(q,qdt)
h = gv.h;
N = gv.N;
H = gv.H;
Nq = gv.Nq;
m = gv.m;
target = gv.target;
% P0 = N(1:6,:);
P1 = N(end-5:end,:);
F1 = [0;0;0;0;0;0];

[~,~,dE_ela,dE_gra,K] = Potential;
[M,C] = M_C_Matrix;
D = 0.005*K;

r = M*(qdt-qdt_)+h*((C+D)*qdt+dE_ela-dE_gra-P1'*F1);

dr = M+h*(C+D+h*K);

f = [r-h*H'*lambda; H*(q_+qdt*h)-target];

df = [dr -h*H'; h*H zeros(m)];

z = z-df\f;

qdt = z(1:Nq);
q = q_+qdt*h;
lambda = z(Nq+1:end);

% f = E_ela-E_gra-F1'*P1*q;
% df = dE_ela-dE_gra-P1'*F1;
end