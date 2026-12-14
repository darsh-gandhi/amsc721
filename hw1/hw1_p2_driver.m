% Data fitting: AMSC721 HW1 P2

clear; close all; format long
%% Given Data from Dr. Allen's Experiment (Using Conversion Equation from OD to CFU/mL)

ovi1_data = [0	47	7	6	0	0	33	21	40	24	4	44	131	8	55	20	12	3	41	28	42	57	21	25	7	98	137	28	62	59	45	0	86	14	2	26	48	5	17	13	30	0];
data_time = [0	2	4	6	8	10	12	16	18	20	22	24	26	30	32	34	36	38	40	42	44	46	48	50	52	54	56	58	60	62	64	66	70	72	74	76	78	80	82	84	92	94];


%z = [(1) phi_e, (2) psi_e, (3) K_M, (4) sigma_e, (5) mu_e, (6) sigma_l, (7) mu_l, (8) delta_l, (9) sigma_p, (10) mu_p, (11) q, (12) mu_m];

% Running the multistart algorithm
lb = [0,0,0,0.4,0,0.2,0,0,0.5,0,0.5,0];
ub = [1,1,1,0.4,1,0.2,1,1,0.5,1,0.5,1];
%z = [(1) phi_e, (2) psi_e, (3) K_M, (4) sigma_e, (5) mu_e, (6) sigma_l, (7) mu_l, (8) delta_l, (9) sigma_p, (10) mu_p, (11) q, (12) mu_m];

E0 = ovi_data(0);
L0 = 0;
P0 = 0;
M0 = 1; % idkkkkkkk???????


% Data-fitting and regularization weight
w = 1;
nu = 0;
% [rho,alpha,eta,beta,sigma,gamma,epsilon,rhom,mu,theta,K1,K2] = SIMLP_MultiStart(datamatrix,I0, L0, P0, OD0,tspan,lb,ub,w,nu) %global minimum