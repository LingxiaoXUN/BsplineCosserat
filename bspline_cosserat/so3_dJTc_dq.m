function dJTc_dq = so3_dJTc_dq(Phi, phi, c)
dBTc_da = so3_dBTc_da(phi, c);
dJTc_dq = Phi'*dBTc_da*Phi;
end