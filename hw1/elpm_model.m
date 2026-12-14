function dydt = elpm_model(~,y,z)
%ELPM : implements the model in MATLAB

%z := params
%z = [(1) phi_e, (2) psi_e, (3) K_M, (4) sigma_e, (5) mu_e, (6) sigma_l, (7) mu_l, (8) delta_l, (9) sigma_p, (10) mu_p, (11) q, (12) mu_m];

dydt = -1.0*ones(size(y));

dydt(1) = z(1)*z(2)*(1 - y(4)/z(3))*y(4) - (z(4) + z(5))*y(1);
dydt(2) = z(4)*y(1) - (z(6) + z(7) + z(8)*y(2))*y(2);
dydt(3) = z(6)*y(2) - (z(9) + z(10))*y(3);
dydt(4) = z(9)*z(11)*y(3) - z(12)*y(4);

end