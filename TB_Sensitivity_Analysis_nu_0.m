% TB_Sensitivity_Analysis_nu2_zero.m
% Sensitivity and elasticity analysis of evolutionary parameters
% for the reduced TB model with nu2 = 0.
%
% Parameters investigated:
%   beta0, gamma0, sigma, phi, psi
%
% Sensitivity analysis:
%   Each parameter is varied from 0.5 to 1.5 times its baseline value.
%   The sensitivity magnitude is the maximum absolute relative change
%   in predicted annual TB incidence over the observation period.
%
% Elasticity analysis:
%   Each parameter is increased by 1%.
%   Signed elasticity gives the direction of the average incidence response.
%   Absolute elasticity gives the average magnitude of the local response.

clear;
clc;
close all;

% LOAD TB DATA

TB_XLSX  = 'Tuberculosis_US_Data_1953_2023.xlsx';
SNP_XLSX = 'SNP.xlsx';

TB_SHEET      = 1;
TB_YEAR_COL   = 'Year';
TB_CASES_COL  = 'TBCases_No__';
TB_DEATHS_COL = 'TBDeaths_No__';

if ~isfile(TB_XLSX)
    error('TB data file not found: %s', TB_XLSX);
end

if ~isfile(SNP_XLSX)
    error('SNP data file not found: %s', SNP_XLSX);
end

Ttb = readtable(TB_XLSX, 'Sheet', TB_SHEET);

year   = Ttb.(TB_YEAR_COL);
cases  = Ttb.(TB_CASES_COL);
deaths = Ttb.(TB_DEATHS_COL);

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

% Align SNP observation times with the epidemiological time scale
tU = tU + 42;

% FIXED EVOLUTIONARY PARAMETERS

fixed.beta0  = 1e-8;
fixed.gamma0 = 0.05;
fixed.Lambda = 2285770;
fixed.mu     = 0.01;
fixed.nu2    = 0;

fixed.S0 = 160000000;
fixed.E0 = 1105930;
fixed.I0 = 1357440;
fixed.T0 = 11273;
fixed.R0 = 10667;
fixed.u0 = 0.5301;

% FITTED PARAMETERS FOR THE REDUCED MODEL

% Parameter ordering:
%
% true_params = [beta1, eta, gamma1, ...
%                k1, k2, rho, nu1, ...
%                phi, psi, sigma]

true_params = [ ...
    0.0999086 ...    % beta1
    0.0100000 ...    % eta
    0.0536028 ...    % gamma1
    0.0282986 ...    % k1
    0.0323457 ...    % k2
    0.731511 ...     % rho
    0.0150436 ...    % nu1
    16.7289 ...      % phi
    7.80284 ...      % psi
    31.5493];      % sigma
  



% BASELINE SIMULATION

[yBase, ~, ~, ~] = ...
    sim_model(true_params, fixed, tTB, tU, year0);

% PARAMETERS TO TEST

parameter_names = {'beta0', 'gamma0', 'sigma', 'phi', 'psi'};

npar = length(parameter_names);

multipliers = 0.5:0.1:1.5;
nmult      = length(multipliers);


% Maximum absolute relative change in annual TB incidence

sensitivity_magnitude = zeros(npar,1);
signed_sensitivity    = zeros(npar,nmult);

for ip = 1:npar

    figure( ...
        'Color', 'w', ...
        'Position', [100 100 900 650]);

    hold on;

    legend_text = cell(nmult + 1,1);
    max_change  = 0;

    for im = 1:nmult

        mult = multipliers(im);

        fixed2 = fixed;
        p2     = true_params;

        switch parameter_names{ip}

            case 'beta0'
                fixed2.beta0 = fixed.beta0*mult;

            case 'gamma0'
                fixed2.gamma0 = fixed.gamma0*mult;

            case 'sigma'
                p2(10) = p2(10)*mult;
            
            case 'phi'
                p2(8) = p2(8)*mult;
            
            case 'psi'
                p2(9) = p2(9)*mult;

            otherwise
                error('Unknown parameter: %s', parameter_names{ip});

        end

        [incidence, ~, ~, ~] = ...
            sim_model(p2, fixed2, tTB, tU, year0);

        % Pointwise relative change in annual TB incidence
        rel_change = ...
            (incidence - yBase)./max(yBase, 1);

        % Mean signed relative response over the observation period
        signed_sensitivity(ip,im) = ...
            100*mean(rel_change);

        % Maximum absolute relative response over the observation period
        change = max(abs(rel_change));

        if change > max_change
            max_change = change;
        end

        % Plot incidence trajectories
        if abs(mult - 1) < 1e-12

            plot( ...
                year, incidence, ...
                'k', ...
                'LineWidth', 3);

        else

            plot( ...
                year, incidence, ...
                'LineWidth', 2);

        end

        legend_text{im} = sprintf('%.1fx', mult);

    end

    % Store maximum sensitivity magnitude as a percentage
    sensitivity_magnitude(ip) = 100*max_change;

    % Add observed TB incidence
    plot( ...
        year, cases, ...
        'ko', ...
        'MarkerFaceColor', 'k', ...
        'MarkerSize', 5);

    legend_text{nmult + 1} = 'Observed incidence';

    xlabel( ...
        'Year', ...
        'FontSize', 18, ...
        'FontWeight', 'bold');

    ylabel( ...
        'Annual TB incidence', ...
        'FontSize', 18, ...
        'FontWeight', 'bold');

    title( ...
        ['Sensitivity to ', parameter_names{ip}], ...
        'FontSize', 18, ...
        'FontWeight', 'bold');

    legend( ...
        legend_text, ...
        'Location', 'best', ...
        'Box', 'off', ...
        'FontSize', 12);

    ax = gca;
    ax.FontSize = 16;
    ax.LineWidth = 1.5;
    ax.Box = 'off';
    ax.TickDir = 'out';

    grid on;

    exportgraphics( ...
        gcf, ...
        ['Sensitivity_', parameter_names{ip}, '_nu2zero.png'], ...
        'Resolution', 300);

end

% SENSITIVITY MAGNITUDE RANKING

figure( ...
    'Color', 'w', ...
    'Position', [100 100 800 600]);

bar(sensitivity_magnitude);

set( ...
    gca, ...
    'XTick', 1:npar, ...
    'XTickLabel', parameter_names, ...
    'FontSize', 15);

ylabel( ...
    'Maximum relative change (%)', ...
    'FontSize', 16, ...
    'FontWeight', 'bold');

title( ...
    'Sensitivity ranking', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

grid on;

exportgraphics( ...
    gcf, ...
    'Sensitivity_Ranking_nu2zero.png', ...
    'Resolution', 300);

% PRINT SENSITIVITY RANKING

disp(' ');
disp('================================================');
disp('Sensitivity Magnitude Ranking');
disp('================================================');

for i = 1:npar

    fprintf( ...
        '%8s : %12.6e %%\n', ...
        parameter_names{i}, ...
        sensitivity_magnitude(i));

end

% SIGNED SENSITIVITY RESPONSE

figure( ...
    'Color', 'w', ...
    'Position', [100 100 900 650]);

hold on;

for ip = 1:npar

    plot( ...
        multipliers, ...
        signed_sensitivity(ip,:), ...
        '-o', ...
        'LineWidth', 2, ...
        'MarkerSize', 6);

end

yline(0, 'k--', 'LineWidth', 1.5);

xlabel( ...
    'Parameter multiplier', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

ylabel( ...
    'Mean relative change in TB incidence (%)', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

title( ...
    'Signed sensitivity of TB incidence', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

legend( ...
    parameter_names, ...
    'Location', 'best', ...
    'Box', 'off', ...
    'FontSize', 13);

ax = gca;
ax.FontSize = 16;
ax.LineWidth = 1.5;
ax.Box = 'off';
ax.TickDir = 'out';

grid on;

exportgraphics( ...
    gcf, ...
    'Signed_Sensitivity_nu2zero.png', ...
    'Resolution', 300);

% PRINT SIGNED SENSITIVITY

disp(' ');
disp('================================================');
disp('Signed Sensitivity by Parameter Multiplier');
disp('================================================');

for ip = 1:npar

    fprintf('\n%s\n', parameter_names{ip});

    for im = 1:nmult

        value = signed_sensitivity(ip,im);

        if value > 1e-10
            direction = 'INCREASES incidence';
        elseif value < -1e-10
            direction = 'DECREASES incidence';
        else
            direction = 'NEGLIGIBLE effect';
        end

        fprintf( ...
            '%.1fx : %12.6e %%   %s\n', ...
            multipliers(im), ...
            value, ...
            direction);

    end

end

% LOCAL ELASTICITY ANALYSIS

% Relative parameter increase used for forward-difference elasticity
perturb = 0.01;

elasticity_signed = zeros(npar,1);
elasticity_abs    = zeros(npar,1);

colors = lines(npar);

for ip = 1:npar

    figure( ...
        'Color', 'w', ...
        'Position', [100 100 900 650]);

    fixed2 = fixed;
    p2     = true_params;

    switch parameter_names{ip}

        case 'beta0'
            fixed2.beta0 = fixed.beta0*(1 + perturb);

        case 'gamma0'
            fixed2.gamma0 = fixed.gamma0*(1 + perturb);

        case 'sigma'
            p2(10) = p2(10)*(1 + perturb);
        
        case 'phi'
            p2(8) = p2(8)*(1 + perturb);
        
        case 'psi'
            p2(9) = p2(9)*(1 + perturb);

        otherwise
            error('Unknown parameter: %s', parameter_names{ip});

    end

    [incidence, ~, ~, ~] = ...
        sim_model(p2, fixed2, tTB, tU, year0);

    % Time-dependent elasticity:
    %
    % E_p(t) approximately equals
    % [(y(p(1+epsilon),t)-y(p,t))/y(p,t)]/epsilon

    Elas = ...
        ((incidence - yBase)./max(yBase, 1e-10))/perturb;

    % Mean signed elasticity over the observation period
    elasticity_signed(ip) = mean(Elas);

    % Mean absolute elasticity over the observation period
    elasticity_abs(ip) = mean(abs(Elas));

    plot( ...
        year, Elas, ...
        'LineWidth', 2, ...
        'Color', colors(ip,:));

    yline(0, 'k--', 'LineWidth', 1.5);

    xlabel( ...
        'Year', ...
        'FontSize', 18, ...
        'FontWeight', 'bold');

    ylabel( ...
        'Elasticity', ...
        'FontSize', 18, ...
        'FontWeight', 'bold');

    title( ...
        ['Elasticity to ', parameter_names{ip}], ...
        'FontSize', 18, ...
        'FontWeight', 'bold');

    grid on;

    ax = gca;
    ax.FontSize = 16;
    ax.LineWidth = 1.5;
    ax.Box = 'off';
    ax.TickDir = 'out';

    exportgraphics( ...
        gcf, ...
        ['Elasticity_', parameter_names{ip}, '_nu2zero.png'], ...
        'Resolution', 300);

end

% ELASTICITY MAGNITUDE RANKING

figure( ...
    'Color', 'w', ...
    'Position', [100 100 800 600]);

bar(elasticity_abs);

set( ...
    gca, ...
    'XTick', 1:npar, ...
    'XTickLabel', parameter_names, ...
    'FontSize', 15);

ylabel( ...
    'Mean absolute elasticity', ...
    'FontSize', 16, ...
    'FontWeight', 'bold');

title( ...
    'Elasticity ranking', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

grid on;

exportgraphics( ...
    gcf, ...
    'Elasticity_Ranking_nu2zero.png', ...
    'Resolution', 300);

% PRINT ELASTICITY RESULTS

disp(' ');
disp('==========================================================');
disp('Elasticity Results');
disp('==========================================================');

for i = 1:npar

    if elasticity_signed(i) > 1e-10
        direction = 'INCREASES incidence';
    elseif elasticity_signed(i) < -1e-10
        direction = 'DECREASES incidence';
    else
        direction = 'NEGLIGIBLE effect';
    end

    fprintf( ...
        '%8s : Signed = %12.6e   Abs = %12.6e   %s\n', ...
        parameter_names{i}, ...
        elasticity_signed(i), ...
        elasticity_abs(i), ...
        direction);

end

% SAVE NUMERICAL RESULTS

sensitivity_table = table( ...
    parameter_names(:), ...
    sensitivity_magnitude, ...
    elasticity_signed, ...
    elasticity_abs, ...
    'VariableNames', { ...
        'Parameter', ...
        'MaximumRelativeChangePercent', ...
        'MeanSignedElasticity', ...
        'MeanAbsoluteElasticity'});

writetable( ...
    sensitivity_table, ...
    'TB_Sensitivity_Elasticity_Results_nu2zero.xlsx');

save( ...
    'TB_Sensitivity_Elasticity_Results_nu2zero.mat', ...
    'true_params', ...
    'fixed', ...
    'parameter_names', ...
    'multipliers', ...
    'sensitivity_magnitude', ...
    'signed_sensitivity', ...
    'elasticity_signed', ...
    'elasticity_abs', ...
    'sensitivity_table');

disp(' ');
disp('Sensitivity and elasticity results were saved successfully.');

% LOCAL FUNCTION: MODEL SIMULATION

function [y1hat, y2hat, yearU, uHatU] = ...
    sim_model(p, fixed, tTB, tU, year0)

    par = fixed;

    par.beta1  = p(1);
    par.eta    = p(2);
    par.gamma1 = p(3);
    par.k1     = p(4);
    par.k2     = p(5);
    par.rho    = p(6);
    par.nu1    = p(7);
    par.phi    = p(8);
    par.psi    = p(9);
    par.sigma  = p(10);
    
    par.nu2 = fixed.nu2;
    
    S0 = fixed.S0;
    E0 = fixed.E0;
    I0 = fixed.I0;
    T0 = fixed.T0;
    R0 = fixed.R0;
    u0 = fixed.u0;

    x0 = [S0; E0; I0; T0; R0; u0];

   

    % Maximum simulation time
    tMax = max([tTB(:); tU(:); 0]);

    rhs = @(t,x)rhs_full(t, x, par);

    options = odeset( ...
        'RelTol', 1e-7, ...
        'AbsTol', 1e-9);

    [tSol, xSol] = ode15s( ...
        rhs, ...
        [0 tMax], ...
        x0, ...
        options);

    % Remove duplicate solver times
    [tSol, idx] = unique(tSol);
    xSol = xSol(idx,:);

    % Interpolate epidemiological states
    xTB = interp1( ...
        tSol, ...
        xSol, ...
        tTB, ...
        'pchip', ...
        'extrap');

    xTB = max(xTB, 0);

    E = xTB(:,2);
    I = xTB(:,3);
    T = xTB(:,4);

    % Observable annual TB incidence
    y1hat = max( ...
        par.k1*E + par.k2*I, ...
        0);

    % Observable TB-related mortality
    y2hat = max( ...
        par.nu1*I + par.nu2*T, ...
        0);

    % Evolutionary trait output
    if isempty(tU)

        uHatU = [];
        yearU = [];

    else

        xU = interp1( ...
            tSol, ...
            xSol, ...
            tU, ...
            'pchip', ...
            'extrap');

        uHatU = xU(:,6);

        if isfinite(year0)
            yearU = year0 + tU;
        else
            yearU = tU;
        end

    end

end

% LOCAL FUNCTION: ODE SYSTEM

function dx = rhs_full(~, x, par)

    S = x(1);
    E = x(2);
    I = x(3);
    T = x(4);
    R = x(5);
    u = x(6);

    N = S + E + I + T + R;

    if N <= 0 || ~isfinite(N)
        dx = zeros(6,1);
        return;
    end

    % Evolution-dependent transmission and recovery
    beta2 = ...
        par.beta0*exp(-(u.^2)/(2*par.phi^2));

    gamma2 = ...
        par.gamma0*exp(-(u.^2)/(2*par.psi^2));

    % Epidemiological equations
    dS = ...
        par.Lambda ...
        - par.beta1*S*I/N ...
        - beta2*S*T/N ...
        - par.mu*S ...
        + par.rho*R;

    dE = ...
        par.beta1*S*I/N ...
        + beta2*S*T/N ...
        - (par.mu + par.eta + par.k1)*E;

    dI = ...
        par.eta*E ...
        - (par.mu + par.gamma1 + par.k2 + par.nu1)*I;

    dT = ...
        par.k1*E ...
        + par.k2*I ...
        - (par.mu + gamma2 + par.nu2)*T;

    dR = ...
        par.gamma1*I ...
        + gamma2*T ...
        - (par.mu + par.rho)*R;

    % Derivatives of the trade-off functions
    beta2prime = ...
        -(u/par.phi^2)*beta2;

    gamma2prime = ...
        -(u/par.psi^2)*gamma2;

    % Auxiliary quantities in the evolutionary equation
    denomE = ...
        par.mu + par.eta + par.k1;

    denomI = ...
        par.mu + par.gamma1 + par.k2 + par.nu1;

    c1 = par.eta/denomE;
    c2 = par.k2/denomI;
    c3 = par.k1/denomE;
    c4 = par.beta1/denomI;

    % Evolutionary trait equation
    du = par.sigma^2*( ...
        (c1*c2)*beta2prime*(S/N) ...
        + c3*beta2prime*(S/N) ...
        + (c1*c4)*gamma2prime*(S/N) ...
        - gamma2prime);

    dx = [dS; dE; dI; dT; dR; du];

end


% Publication Figure: Sensitivity and Elasticity

params = {'\beta_0','\gamma_0','\sigma','\phi','\psi'};



% Use NEW results from the current sensitivity analysis
Sensitivity = sensitivity_magnitude;
Elasticity  = elasticity_signed;

figure('Color','w','Position',[100 100 900 380]);



% Sensitivity
subplot(1,2,1)
bar(Sensitivity)
set(gca,'XTick',1:5,'XTickLabel',params,...
    'FontSize',12,'LineWidth',1.2)
ylabel('Sensitivity (%)','FontSize',13)
title('Sensitivity Analysis','FontSize',14)
box on

% Elasticity
subplot(1,2,2)
bar(Elasticity)
hold on
yline(0,'k-','LineWidth',1);
set(gca,'XTick',1:5,'XTickLabel',params,...
    'FontSize',12,'LineWidth',1.2)
ylabel('Elasticity','FontSize',13)
title('Elasticity Analysis','FontSize',14)
box on

exportgraphics(gcf,'Sensitivity_Elasticity_Figure.pdf',...
    'ContentType','vector');