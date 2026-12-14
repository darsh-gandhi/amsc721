%% Fit the ELPM model to the first half of the egg and adult data, then predict the second half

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

%% Split each data set in half: fit to the first half, predict the second half
nE = ceil(length(tE)/2);                              % number of egg days used for fitting
nM = ceil(length(tM)/2);                              % number of adult days used for fitting
tEfit = tE(1:nE);   yEfit = yE(1:nE);
tMfit = tM(1:nM);   yMfit = yM(1:nM);
fprintf('Fitting to egg days %d-%d and adult days %d-%d\n', tE(1), tE(nE), tM(1), tM(nM))
fprintf('Predicting egg days %d-%d and adult days %d-%d\n', tE(nE+1), tE(end), tM(nM+1), tM(end))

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
       1       0       1       % 8  delta_L  (guess 1; with 0.01 the starting run blows up)
       0.3     0.3     0.3     % 9  sigma_P
       0.05    0       1       % 10 mu_P
       0.5     0.5     0.5     % 11 q
       1/21    1/21    1/21    % 12 mu_M
       yE(1)   yE(1)   yE(1)   % 13 E(0)
       1       0       500     % 14 L(0)
       1       0       300     % 15 P(0)
       yM(1)   yM(1)   yM(1)   % 16 M(0)
       1       0       100 ];  % 17 c_M  (females caught = c_M * M)

p0 = P(:,1);
lb = P(:,2);
ub = P(:,3);

%% Fit: minimize the squared errors for eggs plus adults, first half only
% Each part is divided by the variance of its data so that the eggs do not
% swamp the adults (egg averages are several times larger than adult averages).
sse = @(p) sum((modelState(p, tEfit, 1) - yEfit).^2) / var(yEfit) ...
         + sum((p(17)*modelState(p, tMfit, 4) - yMfit).^2) / var(yMfit);

options = optimoptions('fmincon', 'Display', 'iter', 'MaxFunctionEvaluations', 20000);
pFit = fmincon(sse, p0, [], [], [], [], lb, ub, [], options);

%% Results
names = {'phi_E','psi_E','K_M','sigma_E','mu_E','sigma_L','mu_L','delta_L', ...
         'sigma_P','mu_P','q','mu_M','E(0)','L(0)','P(0)','M(0)','c_M'};
for i = 1:length(pFit)
    fprintf('%-8s = %.4g\n', names{i}, pFit(i));
end
fprintf('SSE (fitted half) = %.4g\n', sse(pFit));

%% Relative l2 error percentage: sqrt( sum((model - data)^2) / sum(data^2) ) * 100
modelE = modelState(pFit, tE, 1);                 % model eggs on all egg days
modelM = pFit(17)*modelState(pFit, tM, 4);        % model catches on all adult days

iEfit = 1:nE;   iEpred = nE+1:length(tE);         % egg days: fitted / predicted
iMfit = 1:nM;   iMpred = nM+1:length(tM);         % adult days: fitted / predicted

errE_fit  = sqrt(sum((modelE(iEfit)  - yE(iEfit)).^2)  / sum(yE(iEfit).^2))  * 100;
errE_pred = sqrt(sum((modelE(iEpred) - yE(iEpred)).^2) / sum(yE(iEpred).^2)) * 100;
errM_fit  = sqrt(sum((modelM(iMfit)  - yM(iMfit)).^2)  / sum(yM(iMfit).^2))  * 100;
errM_pred = sqrt(sum((modelM(iMpred) - yM(iMpred)).^2) / sum(yM(iMpred).^2)) * 100;

fprintf('Relative l2 error, eggs:   %.2f%% on the fitted half, %.2f%% on the predicted half\n', errE_fit, errE_pred);
fprintf('Relative l2 error, adults: %.2f%% on the fitted half, %.2f%% on the predicted half\n', errM_fit, errM_pred);

%% Goodness of fit for each data set
% fitStats('Eggs', modelE, yE, tE)
% fitStats('Adults', modelM, yM, tM)

[t, y] = ode15s(@(t, y) elpm(t, y, pFit), [0 max([tE; tM])], pFit(13:16));

% Filled dots: data used for fitting. Open dots: data the model is predicting.
% Dashed line: last day used for fitting.
subplot(2, 1, 1)
scatter(tE(iEfit), yE(iEfit), 'k', 'filled')
hold on
scatter(tE(iEpred), yE(iEpred), 'k')
plot(t, y(:,1), 'b-', 'LineWidth', 2)
plot([tE(nE) tE(nE)], ylim, 'k--')
ylabel('Eggs (daily average)')
legend('Fitted data', 'Held-out data', 'Model E(t)', 'Location', 'best')

subplot(2, 1, 2)
scatter(tM(iMfit), yM(iMfit), 'k', 'filled')
hold on
scatter(tM(iMpred), yM(iMpred), 'k')
plot(t, pFit(17)*y(:,4), 'r-', 'LineWidth', 2)
plot([tM(nM) tM(nM)], ylim, 'k--')
xlabel('Days since 17 July 2014')
ylabel('Biting females (daily average)')
legend('Fitted data', 'Held-out data', 'Model c_M M(t)', 'Location', 'best')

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