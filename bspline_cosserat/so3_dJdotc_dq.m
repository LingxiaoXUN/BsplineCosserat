function dJdotc_dq = so3_dJdotc_dq(Phi, phi, dphi_dt, c)
% dBTc_da = so3_dBTc_da(phi, c);
% d_dBTc_da_ds = Ndiff(dBTc_da, c, phi, dphi_ds);
% dJprimeTc_dq = Phi' * d_dBTc_da_ds * Phi + dPhi_ds' * dBTc_da * Phi + Phi' * dBTc_da * dPhi_ds;
dJc_dq = so3_dJc_dq(Phi, phi, c);
dt = 1e-8;
phi_ = phi + dphi_dt * dt;
dJc_dq_ = so3_dJc_dq(Phi, phi_, c);
dJdotc_dq = (dJc_dq_ - dJc_dq) / dt;
end

% function d_dBTc_da_ds = Ndiff(dBTc_da, c, phi, dphi_ds)
% ds = 1e-10;
% phi_ = phi + dphi_ds * ds;
% dBTc_da_ = so3_dBTc_da(phi_, c);
% d_dBTc_da_ds = (dBTc_da_ - dBTc_da) / ds;
% end