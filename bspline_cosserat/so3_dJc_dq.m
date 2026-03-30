function dJc_dq = so3_dJc_dq(Phi, phi, c)
c = Phi*c;
dBc_da = so3_dBc_da(phi, c);
dJc_dq = dBc_da*Phi;
end