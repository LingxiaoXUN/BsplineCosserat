function dJprimeTc_dq = so3_dJprimeTc_dq(Phi, dPhi_ds, phi, dphi_ds, c)
% dBTc_da = so3_dBTc_da(phi, c);
% d_dBTc_da_ds = Ndiff(dBTc_da, c, phi, dphi_ds);
% dJprimeTc_dq = Phi' * d_dBTc_da_ds * Phi + dPhi_ds' * dBTc_da * Phi + Phi' * dBTc_da * dPhi_ds;
dJTc_dq = so3_dJTc_dq(Phi, phi, c);
ds = 1e-8;
Phi_ = Phi + dPhi_ds*ds;
phi_ = phi + dphi_ds * ds;
dJTc_dq_ = so3_dJTc_dq(Phi_, phi_, c);
dJprimeTc_dq = (dJTc_dq_ - dJTc_dq) / ds;
end

% function d_dBTc_da_ds = Ndiff(dBTc_da, c, phi, dphi_ds)
% ds = 1e-10;
% phi_ = phi + dphi_ds * ds;
% dBTc_da_ = so3_dBTc_da(phi_, c);
% d_dBTc_da_ds = (dBTc_da_ - dBTc_da) / ds;
% end