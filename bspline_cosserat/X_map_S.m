function X_map_S(q,c)
global gv
N = gv.N;
Nds = gv.Nds;
nx = gv.nx;
ns = gv.ns;
Nq = gv.Nq;
L = gv.L_total;
S = gv.S;

Bound = gv.Bound;
Jctos = gv.Jctos;
Bounddx = gv.Bounddx;
Jctods = gv.Jctods;

dsdX_list = zeros(nx+1,1);

Sx = zeros(1,nx+1);
Nx = zeros(6,Nq);
Nxds = zeros(6,Nq);
ds = S(2)-S(1);

E = 0;
dEdq = zeros(1,Nq);
dEdqdq = zeros(Nq,Nq);
for i = 1:ns+1
    Nsds = Nds(6*i-5:6*i,:);
    BNsds = Nsds(4:6,:);
    ads = Nsds*q;
    pds = ads(4:6);
    dlds = sqrt(pds'*pds);
    dldsdq = (1/dlds)*pds'*BNsds;
    e = (dlds-L)^2;
    dedq = 2*(dlds-L)*dldsdq;
    dedqdq = 2*(dldsdq'*dldsdq);
    if i>1
    E = E+(e_+e)*ds/2;
    dEdq = dEdq+(dedq_+dedq)*ds/2;
    dEdqdq = dEdqdq+(dedqdq_+dedqdq)*ds/2;
    end
    e_= e;
    dedq_= dedq;
    dedqdq_= dedqdq;
end
for i = 1:nx+1
    %%compute s
    s = Bound(i)+Jctos(i,:)*c;
    dsdx = Bounddx(i)+Jctods(i,:)*c;
   
    dsdX_list(i) = dsdx;
    Sx(i) = s;
    %%find index of s
    k = floor(s/ds)+1;
    k = min(k,ns);
    %%set N Nds
    Ns1 = N(6*k-5:6*k,:);
    Ns2 = N(6*(k+1)-5:6*(k+1),:);

    Nsds1 = Nds(6*k-5:6*k,:);
    Nsds2 = Nds(6*(k+1)-5:6*(k+1),:);
    a1 = (k*ds-s)/ds;b1 = (s-(k-1)*ds)/(ds);

    Ns = a1*Ns1+b1*Ns2;
    Nsds = a1*Nsds1+b1*Nsds2;

    Nx(6*i-5:6*i,:) = Ns;
    Nxds(6*i-5:6*i,:) = Nsds;

    % dsdX = (S(end)-S(1))/L;
    % dsdX_list(i) = dsdX;
end
gv.Sx = Sx;
gv.Nx = Nx;
gv.Nxds = Nxds;
gv.dsdX_list = dsdX_list;
gv.dsdXdc_list = Jctods;
gv.E = E;
gv.dEdq = dEdq;
gv.dEdqdq = dEdqdq;