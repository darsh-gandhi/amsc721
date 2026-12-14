clear; close;

%% data for initial figure

years = [1790	1800	1810	1820	1830	1840	1850	1860	1870	1880	1890	1900	1910	1920	1930	1940	1950	1960	1970	1980	1990	2000	2010	2020];
us_census = [3929214 5308483	7239881	9638453	12866020	17069453	23191876	31443321	38558371	50189209	62979766	76212168	92228496	106021537	123202624	132164569	151325798	179323175	203211926	226545805	248709873	281421906	308745538	331449281];
ftw_census = [-1	-1	-1	-1	-1	-1	-1	-1	-1	6663	23076	26668	73312	106482	163447	177662	278778	356268	393476	385164	447619	534697	741206	918915];
tx_census = [-1	-1	-1	-1	-1	-1	212592	604215	818579	1591749	2235527	3048710	3896542	4663228	5824715	6414824	7711194	9579677	11196730	14229191	16986510	20851820	25145561	29145505];

figure
plot(years,us_census, years,tx_census, years,ftw_census,'LineWidth',1.5)
ylim([0 3.5e8])
xlim([1790 2020])
legend('US','Texas','Fort Worth')

%% data for curve-fitting

xdata = years-1790;
ydata = us_census;

Pn = us_census(1:end-1);
Pn1 = us_census(2:end);

options = optimoptions('lsqcurvefit', 'Display', 'off');

fun_beverton = @(p, x) (p(1) .* x) ./ (1 + (x ./ p(2)));

% Initial guess for [a, b]
% 'a' is the intrinsic growth rate (e.g., 1.1 for 10% growth)
% 'b' relates to carrying capacity, guess the max population
x0_bev = [2, 4.5*max(us_census)]; 

bev_params = lsqcurvefit(fun_beverton, x0_bev, Pn, Pn1, [], [], options);
a_fit = bev_params(1);
b_fit = bev_params(2);

N = length(us_census);
sim_bev = zeros(N,1);
sim_bev(1) = us_census(1);

% Iteratively apply the fitted models
for i = 1:(N-1)
    sim_bev(i+1) = fun_beverton(bev_params, sim_bev(i));
end

%% plot

figure
scatter(years, us_census,'filled','r')
hold on
plot(years, sim_bev,'LineWidth',1.5)

%%

Pn_scaled = us_census(1:end-1)/1e6;
Pn1_scaled = us_census(2:end)/1e6;

lb = [0.1, max(Pn1_scaled)];
ub = [5, 50*max(Pn_scaled)];
% x0 = (lb.*ub).^(1/2);
x0 = [1.1, 2*max(Pn_scaled)];

% Tighten tolerances for the local solver
local_options = optimoptions('lsqcurvefit', ...
    'Display', 'off', ...
    'StepTolerance', 1e-10, ...
    'FunctionTolerance', 1e-10, ...
    'OptimalityTolerance', 1e-10);

% Define the problem structure for the solver
problem = createOptimProblem('lsqcurvefit', 'x0', x0, ...
    'objective', fun_beverton, 'xdata', Pn_scaled, 'ydata', Pn1_scaled,...
    'lb',lb,'ub',ub,'options',local_options);

% Create a MultiStart object
ms = MultiStart('Display', 'iter');
num_start_points = 50;

% Run the solver with 50 randomly generated starting points
[best_params, min_error, exitflag, output] = run(ms, problem, num_start_points);

fprintf('\n--- RESULTS ---\n');
fprintf('Exit Flag: %d\n', exitflag);
fprintf('a = %.4f (Bound: %d to %d)\n', best_params(1), lb(1), ub(1));
fprintf('b = %.4f (Bound: %.4f to %.4f)\n', best_params(2), lb(2), ub(2));

% fprintf('Global Best Parameters:\n a = %.4f\n b = %.0f\n', best_params(1), best_params(2));
% fprintf('Minimum Error = %e\n', min_error);

a_bev_best = best_params(1);
b_bev_best = best_params(2);

N = length(us_census);
sim_bev = zeros(N,1);
sim_bev(1) = Pn_scaled(1);

% Iteratively apply the fitted models
for i = 1:(N)
    sim_bev(i+1) = fun_beverton(best_params, sim_bev(i));
end

figure
scatter([years 2030], [us_census.*1e-6 -1],'filled','r')
hold on
plot([years 2030], sim_bev,'LineWidth',1.5)