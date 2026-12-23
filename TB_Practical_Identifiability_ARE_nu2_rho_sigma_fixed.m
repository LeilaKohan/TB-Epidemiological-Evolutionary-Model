% Practical identifiability analysis for the TB model
% with nu2 = 0, rho, and sigma fixed.
%
% Estimated parameters:
% beta1, eta, gamma1, k1, k2, nu1, phi, psi
clear;
clc;
close all;

% FIXED PARAMETERS

fixed.beta0  = 1e-8;
fixed.gamma0 = 0.05;

fixed.Lambda = 2285770;
fixed.mu     = 0.01;

fixed.nu2    = 0;
fixed.rho    = 0.731510534494848;
fixed.sigma  = 31.5492891992077;

fixed.S0 = 160000000;
fixed.E0 = 1105930;
fixed.I0 = 1357440;
fixed.T0 = 11273;
fixed.R0 = 10667;
fixed.u0 = 0.5301;

% Estimated parameters:
% [beta1 eta gamma1 k1 k2 nu1 phi psi]


% Refitted parameters after fixing nu2 = 0, rho, and sigma
% [beta1 eta gamma1 k1 k2 nu1 phi psi]

true_params = [ ...
    0.0998964203221591 ...   % beta1
    0.0100000002627830 ...   % eta
    0.0536014357560684 ...   % gamma1
    0.0282982587763438 ...   % k1
    0.0323454060302591 ...   % k2
    0.0150436984635254 ...   % nu1
    16.7289265204804   ...   % phi
    7.80283748088436 ];      % psi



param_names = {'beta1','eta','gamma1','k1','k2','nu1','phi','psi'};



num_params = length(true_params);

% LOAD DATA

TB_XLSX  = 'Tuberculosis_US_Data_1953_2023.xlsx';
SNP_XLSX = 'SNP.xlsx';

if ~isfile(TB_XLSX)
    error('TB data file not found: %s', TB_XLSX);
end

if ~isfile(SNP_XLSX)
    error('SNP data file not found: %s', SNP_XLSX);
end

Ttb = readtable(TB_XLSX);

year   = Ttb.Year;
cases  = Ttb.TBCases_No__;
deaths = Ttb.TBDeaths_No__;

ok = ~(isnan(year) | isnan(cases) | isnan(deaths));
year   = year(ok);
cases  = cases(ok);
deaths = deaths(ok);

[year, idx] = sort(year);
cases  = cases(idx);
deaths = deaths(idx);

year0 = year(1);
tTB   = year - year0;

% LOAD SNP DATA

Tsnp = readtable(SNP_XLSX);

tU   = Tsnp{:,1}/365.25;
uObs = Tsnp{:,2};

ok = ~(isnan(tU) | isnan(uObs));
tU   = tU(ok);
uObs = uObs(ok);

[tU, iu] = sort(tU);
uObs = uObs(iu);

tU = tU + 42;

% PARAMETER BOUNDS

lb = [1e-6 1e-2 1e-4 1e-6 1e-6 1e-6 0.2 0.2];
ub = [50   5    5    5    5    2    50  50];


if length(lb) ~= num_params || length(ub) ~= num_params
    error('Bounds must have the same length as true_params.');
end

% WEIGHTS

w1 = 5;
w2 = 10;
w3 = 1;

% OPTIMIZATION OPTIONS

opts = optimoptions('fmincon', ...
    'Display','off', ...
    'Algorithm','interior-point', ...
    'MaxFunctionEvaluations',2e5, ...
    'MaxIterations',2e4, ...
    'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

% PRACTICAL IDENTIFIABILITY SETTINGS

noise_levels = [0.01 0.05 0.10 0.20 0.30];
num_noise    = length(noise_levels);
num_iter     = 1000;

total_ARE      = NaN(num_noise,num_params);
successful_fits = zeros(num_noise,1);

rng('default');

% BASELINE MODEL OUTPUT

[y1_true, y2_true, ~, u_true] = ...
    sim_model(true_params, fixed, tTB, tU, year0);

s_u = std(uObs);

% MONTE CARLO LOOP

for ni = 1:num_noise

    sigma_noise = noise_levels(ni);

    fprintf('\nStarting noise level %.2f\n', sigma_noise);

    param_estimates = NaN(num_params,num_iter);

    parfor iter = 1:num_iter

        if mod(iter,100) == 0
            fprintf('Noise %.2f | Iteration %d of %d\n', ...
                sigma_noise, iter, num_iter);
        end

        % Add multiplicative Gaussian noise
        y1_noisy = y1_true + ...
            sigma_noise*randn(size(y1_true)).*y1_true;

        y2_noisy = y2_true + ...
            sigma_noise*randn(size(y2_true)).*y2_true;

        u_noisy = u_true + ...
            sigma_noise*randn(size(u_true)).*u_true;

      

        % Objective function for the noisy realization
        obj_noisy = @(p)obj_joint_noisy( ...
        p, fixed, tTB, y1_noisy, y2_noisy, ...
        tU, u_noisy, w1, w2, w3, s_u);

        try
            [p_est,~,exitflag] = fmincon( ...
                obj_noisy, true_params, ...
                [],[],[],[],lb,ub,[],opts);

            if exitflag > 0 && all(isfinite(p_est))
                param_estimates(:,iter) = p_est(:);
            end

        catch
            % Failed fits remain NaN.
        end

    end  % parfor

    % Count successful complete parameter vectors
    successful_idx = all(isfinite(param_estimates),1);
    successful_fits(ni) = sum(successful_idx);

    fprintf('Noise %.2f: %d successful fits out of %d\n', ...
        sigma_noise, successful_fits(ni), num_iter);

    % Compute ARE for each parameter
    for pi = 1:num_params

        valid_idx = isfinite(param_estimates(pi,:));

        if any(valid_idx)
            total_ARE(ni,pi) = 100*mean( ...
                abs(param_estimates(pi,valid_idx) - true_params(pi)) ...
                ./ abs(true_params(pi)));
        else
            total_ARE(ni,pi) = NaN;
        end

    end

    fprintf('Finished noise level %.2f\n', sigma_noise);

end  % noise-level loop

% DISPLAY RESULTS

disp('===== Average Relative Estimation Error (ARE %) =====');

ARE_table = array2table( ...
    total_ARE, ...
    'VariableNames',param_names, ...
    'RowNames',{'1%','5%','10%','20%','30%'});

disp(ARE_table);

disp('===== Successful Fits =====');

success_table = table( ...
    noise_levels(:), successful_fits, ...
    'VariableNames',{'NoiseLevel','SuccessfulFits'});

disp(success_table);

% SAVE RESULTS FOR THIS ARE ANALYSIS

results_file = 'TB_ARE_results_nu2_rho_sigma_fixed.mat';

save(results_file, ...
    'total_ARE', ...
    'ARE_table', ...
    'successful_fits', ...
    'success_table', ...
    'noise_levels', ...
    'num_iter', ...
    'true_params', ...
    'param_names', ...
    'fixed', ...
    'lb', ...
    'ub', ...
    'w1', ...
    'w2', ...
    'w3');

fprintf('\nResults saved to:\n%s\n', results_file);

% LOCAL FUNCTIONS

function J = obj_joint_noisy(p, fixed, tTB, cases_noisy, deaths_noisy, ...
    tU, u_noisy, w1, w2, w3, s_u)

    [y1hat, y2hat, ~, uHatU] = ...
        sim_model(p, fixed, tTB, tU, NaN);

    r1 = log(y1hat + 1) - log(cases_noisy(:) + 1);
    r2 = log(y2hat + 1) - log(deaths_noisy(:) + 1);

    if any(~isfinite(r1)) || any(~isfinite(r2))
        J = 1e50;
        return;
    end

    J = w1*sum(r1.^2) + w2*sum(r2.^2);

 
    r3 = (uHatU - u_noisy(:))/s_u;

    if any(~isfinite(r3))
        J = 1e50;
        return;
    end

    J = J + w3*sum(r3.^2);

    if ~isfinite(J)
        J = 1e50;
    end
end

function [y1hat, y2hat, yearU, uHatU] = ...
    sim_model(p, fixed, tTB, tU, year0)

    par = fixed;

  

    par.beta1  = p(1);
    par.eta    = p(2);
    par.gamma1 = p(3);
    par.k1     = p(4);
    par.k2     = p(5);
    par.nu1    = p(6);
    par.phi    = p(7);
    par.psi    = p(8);
    
    par.rho    = fixed.rho;
    par.sigma  = fixed.sigma;
    par.nu2    = fixed.nu2;

   

    S0 = fixed.S0;
    E0 = fixed.E0;
    I0 = fixed.I0;
    T0 = fixed.T0;
    R0 = fixed.R0;
    u0 = fixed.u0;

    x0 = [S0; E0; I0; T0; R0; u0];

    tMax = max([tTB(:); tU(:); 0]);
    rhs  = @(t,x)rhs_full(t,x,par);

    oopt = odeset('RelTol',1e-7,'AbsTol',1e-9);

    [tSol,xSol] = ode15s(rhs,[0 tMax],x0,oopt);

    [tSolU,iu] = unique(tSol);
    xSolU = xSol(iu,:);

    xTB = interp1(tSolU,xSolU,tTB,'pchip','extrap');
    xTB = max(xTB,0);

    E = xTB(:,2);
    I = xTB(:,3);

    y1hat = max(par.k1*E + par.k2*I,0);
    y2hat = max(par.nu1*I,0);

    if isempty(tU)
        uHatU = [];
        yearU = [];
    else
        xU = interp1(tSolU,xSolU,tU,'pchip','extrap');
        uHatU = xU(:,6);

        if isfinite(year0)
            yearU = year0 + tU;
        else
            yearU = tU;
        end
    end
end

function dx = rhs_full(~,x,par)

    S = x(1);
    E = x(2);
    I = x(3);
    T = x(4);
    R = x(5);
    u = x(6);

    N = S + E + I + T + R;

    if ~isfinite(N) || N <= 0
        dx = zeros(6,1);
        return;
    end

    beta2  = par.beta0*exp(-(u.^2)/(2*par.phi^2));
    gamma2 = par.gamma0*exp(-(u.^2)/(2*par.psi^2));

    dS = par.Lambda ...
        - par.beta1*S*I/N ...
        - beta2*S*T/N ...
        - par.mu*S ...
        + par.rho*R;

    dE = par.beta1*S*I/N ...
        + beta2*S*T/N ...
        - (par.mu + par.eta + par.k1)*E;

    dI = par.eta*E ...
        - (par.mu + par.gamma1 + par.k2 + par.nu1)*I;

    dT = par.k1*E ...
        + par.k2*I ...
        - (par.mu + gamma2 + par.nu2)*T;

    dR = par.gamma1*I ...
        + gamma2*T ...
        - (par.mu + par.rho)*R;

    beta2prime  = -(u/par.phi^2)*beta2;
    gamma2prime = -(u/par.psi^2)*gamma2;

    denomE = par.mu + par.eta + par.k1;
    denomI = par.mu + par.gamma1 + par.k2 + par.nu1;

    p1 = par.eta/denomE;
    p2 = par.k2/denomI;
    p3 = par.k1/denomE;
    q2 = par.beta1/denomI;

    du = par.sigma^2*( ...
        (p1*p2)*beta2prime*(S/N) ...
        + p3*beta2prime*(S/N) ...
        + (p1*q2)*gamma2prime*(S/N) ...
        - gamma2prime );

    dx = [dS; dE; dI; dT; dR; du];
end


