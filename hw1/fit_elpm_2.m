%% Fit the ELPM mosquito model to daily-average ovitrap eggs and biting adult females (least squares, fmincon)

clear; close all

%% Egg data
% Columns of ovitrap_egg.csv (separated by ;):
% StickySheetNumber;Date;OvitrapID;Site;DaysInField;StartH20;EndH2O;NrEggs;Note;lat;long
% Read the first 8 columns and skip the rest of each line (%*[^\n]).
fid  = fopen('ovitrap_egg.csv');
data = textscan(fid, '%f %s %s %s %s %f %f %f %*[^\n]', 'Delimiter', ';', 'HeaderLines', 1);
fclose(fid);

dateStr  = data{2};                                   % e.g. '17/07/2014'
siteName = data{4};                                   % 'Orto' or 'Anatomia'
eggs     = data{8};                                   % eggs counted (NaN if missing)

keep = ~isnan(eggs);                                  % use every count from every trap
% keep = ~isnan(eggs) & strcmp(siteName, 'Orto');     % or use only one site
tE = datenum(dateStr(keep), 'dd/mm/yyyy') - datenum(2014, 7, 17);   % days since 17 July 2014
yE = eggs(keep);
fprintf('%d egg counts loaded\n', length(yE))

% Average all egg counts collected on the same day
days = unique(tE);
yAvg = zeros(size(days));
for i = 1:length(days)
    yAvg(i) = mean(yE(tE == days(i)));
end
tE = days;
yE = yAvg;
fprintf('%d days of egg data\n', length(yE))

%% Adult female data (human landing catches, females caught per 15 minutes)
% Columns of manica_adult_female_mosq.csv (separated by ;):
% Date;Technicians;lat and long;Spot;Female_albopictus;Male_albopictus
% %[^;] reads the "lat and long" text, which contains spaces.
fid  = fopen('manica_adult_female_mosq.csv');
data = textscan(fid, '%s %s %[^;] %s %f %f', 'Delimiter', ';', 'HeaderLines', 1);
fclose(fid);

dateStr = data{1};                                    % e.g. '21/07/2014'
spot    = data{4};                                    % 'Orto1', 'Orto2', 'Anatomia1', 'Anatomia2'
females = data{5};                                    % biting females caught

keep = ~isnan(females);                               % use every catch at every spot
% keep = ~isnan(females) & strncmp(spot, 'Orto', 4);  % or use only one site
tM = datenum(dateStr(keep), 'dd/mm/yyyy') - datenum(2014, 7, 17);   % days since 17 July 2014
yM = females(keep);
fprintf('%d adult catches loaded\n', length(yM))

% Average all adult catches made on the same day
days = unique(tM);
yAvg = zeros(size(days));
for i = 1:length(days)
    yAvg(i) = mean(yM(tM == days(i)));
end
tM = days;
yM = yAvg;
fprintf('%d days of adult data\n', length(yM))

%% Parameters and initial conditions
% To fix a value you already know, set guess, lower and upper all to that value.
%      guess   lower   upper
P = [  39      37      41      % 1  phi_E
       0.5     0       1       % 2  psi_E
       200     100     10^6    % 3  K_M
       0.4     0.4     0.4     % 4  sigma_E
       0.05    0       1       % 5  mu_E
       0.14    0.14    0.14    % 6  sigma_L
       0.05    0       1       % 7  mu_L
       0.01    0       1       % 8  delta_L
       0.3     0.3     0.3     % 9  sigma_P
       0.05    0       1       % 10 mu_P
       0.5     0.5     0.5     % 11 q
       1/21    1/21    1/21    % 12 mu_M
       yE(1)   yE(1)   yE(1)   % 13 E(0)
       250       0     500     % 14 L(0)
       250       0     500     % 15 P(0)
       yM(1)   yM(1)   yM(1)   % 16 M(0)
       1       0       100 ];  % 17 c_M  (females caught = c_M * M)

p0 = P(:,1);
lb = P(:,2);
ub = P(:,3);

%% Fit: minimize the squared errors for eggs plus adults
% Each part is divided by the variance of its data so that the eggs do not
% swamp the adults (egg averages are several times larger than adult averages).
sse = @(p) sum((modelState(p, tE, 1) - yE).^2) / var(yE) ...
         + sum((p(17)*modelState(p, tM, 4) - yM).^2) / var(yM);

options = optimoptions('fmincon', 'Display', 'iter', 'MaxFunctionEvaluations', 20000);
pFit = fmincon(sse, p0, [], [], [], [], lb, ub, [], options);

%% Results
names = {'phi_E','psi_E','K_M','sigma_E','mu_E','sigma_L','mu_L','delta_L', ...
         'sigma_P','mu_P','q','mu_M','E(0)','L(0)','P(0)','M(0)','c_M'};
for i = 1:length(pFit)
    fprintf('%-8s = %.4g\n', names{i}, pFit(i));
end
fprintf('SSE = %.4g\n', sse(pFit));

%% Relative l2 error percentage: sqrt( sum((model - data)^2) / sum(data^2) ) * 100
modelE = modelState(pFit, tE, 1);                 % model eggs on the egg days
modelM = pFit(17)*modelState(pFit, tM, 4);        % model catches on the adult days

errE = sqrt(sum((modelE - yE).^2) / sum(yE.^2)) * 100;
errM = sqrt(sum((modelM - yM).^2) / sum(yM.^2)) * 100;
fprintf('Relative l2 error, eggs:   %.2f%%\n', errE);
fprintf('Relative l2 error, adults: %.2f%%\n', errM);


tCut = 40;                          % cutoff, in days since 17 July 2014 (74 = 29 September)

bE = tE <= tCut;   aE = tE > tCut;  % egg days up to / after the cutoff
bM = tM <= tCut;   aM = tM > tCut;  % adult days up to / after the cutoff

errE_before = sqrt(sum((modelE(bE) - yE(bE)).^2) / sum(yE(bE).^2)) * 100;
errE_after  = sqrt(sum((modelE(aE) - yE(aE)).^2) / sum(yE(aE).^2)) * 100;
errM_before = sqrt(sum((modelM(bM) - yM(bM)).^2) / sum(yM(bM).^2)) * 100;
errM_after  = sqrt(sum((modelM(aM) - yM(aM)).^2) / sum(yM(aM).^2)) * 100;

fprintf('Eggs:   %.2f%% up to day %d, %.2f%% after\n', errE_before, tCut, errE_after);
fprintf('Adults: %.2f%% up to day %d, %.2f%% after\n', errM_before, tCut, errM_after);

%% Goodness of fit for each data set
% fitStats('Eggs', modelE, yE, tE)
% fitStats('Adults', modelM, yM, tM)

[t, y] = ode15s(@(t, y) elpm(t, y, pFit), [0 max([tE; tM])], pFit(13:16));

subplot(2, 1, 1)
scatter(tE, yE, 'k','filled')
hold on
plot(t, y(:,1), 'b-', 'LineWidth', 2)
ylabel('Eggs (daily average)')
legend('Observed', 'E(t)', 'Location', 'northeast')

subplot(2, 1, 2)
scatter(tM, yM, 'k', 'filled')
hold on
plot(t, pFit(17)*y(:,4), 'r-', 'LineWidth', 2)
xlabel('Days since 17 July 2014')
ylabel('Mosquitoes (daily average)')
legend('Observed', 'c_MM(t)', 'Location', 'northeast')

% Residuals (data - model): runs of points above or below zero show what the model misses
% figure
% subplot(2, 1, 1)
% plot(tE, yE - modelE, 'ko', [0 max(tE)], [0 0], 'b-')
% ylabel('Egg residual')
% subplot(2, 1, 2)
% plot(tM, yM - modelM, 'ko', [0 max(tM)], [0 0], 'r-')
% xlabel('Days since 17 July 2014')
% ylabel('Adult residual')


%% Model: E, L, P, M
function dydt = elpm(t, y, p)
    E = y(1);  L = y(2);  P = y(3);  M = y(4);
    
    phiE = p(1);   psiE = p(2);  KM   = p(3);   sigmaE = p(4);  muE = p(5);
    sigmaL = p(6); muL  = p(7);  deltaL = p(8); sigmaP = p(9);  muP = p(10);
    q = p(11);     muM  = p(12);
    
    dE = phiE*psiE*(1 - M/KM)*M - (sigmaE + muE)*E;
    dL = sigmaE*E - (sigmaL + muL + deltaL*L)*L;
    dP = sigmaL*L - (sigmaP + muP)*P;
    dM = q*sigmaP*P - muM*M;
    
    dydt = [dE; dL; dP; dM];
end

%% Model state k at the data days: k = 1 eggs, 2 larvae, 3 pupae, 4 adult females
function out = modelState(p, tData, k)
    tModel = unique([0; tData]);                    % day 0 plus every sampling day, sorted
    options = odeset('RelTol', 1e-6, 'AbsTol', 1e-6);
    [t, y] = ode15s(@(t, y) elpm(t, y, p), tModel, p(13:16), options);
    
    if length(t) < length(tModel)                   % solver failed for these parameter values
        out = 1e6*ones(size(tData));                % return a huge error so fmincon avoids them
        return
    end
    
    out = interp1(t, y(:,k), tData);                % model state k on each data day
end

%% Goodness-of-fit numbers for one data set
function fitStats(name, model, y, t)
    n   = length(y);
    SSE = sum((model - y).^2);              % squared error of the model
    SST = sum((y - mean(y)).^2);            % squared error of a flat line at the overall mean
    
    % Best any curve can do: pass through the mean of all counts on each day.
    % What is left is the scatter between traps on the same day.
    days = unique(t);
    SSP  = 0;
    for i = 1:length(days)
        yDay = y(t == days(i));
        SSP  = SSP + sum((yDay - mean(yDay)).^2);
    end
    
    fprintf('\n%s (n = %d)\n', name, n);
    fprintf('  SSE of the model           = %.4g\n', SSE);
    fprintf('  SSE of a flat line         = %.4g\n', SST);
    fprintf('  SSE best possible          = %.4g\n', SSP);
    fprintf('  R^2                        = %.3f   (best possible %.3f)\n', 1 - SSE/SST, 1 - SSP/SST);
    fprintf('  RMSE                       = %.3g   (typical error per count)\n', sqrt(SSE/n));
    fprintf('  Improvable error still left = %.0f%%\n', 100*(SSE - SSP)/(SST - SSP));
end