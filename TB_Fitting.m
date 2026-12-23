% TB_FIT.m
%
% Observations:
%   y1(t) = k1*E + k2*I
%   y2(t) = nu1*I + nu2*T
%   y3(t) = u(t)

clear; close all; clc;

TB_XLSX  = 'Tuberculosis_US_Data_1953_2023.xlsx';
SNP_XLSX = 'SNP.xlsx';

TB_SHEET      = 1;
TB_YEAR_COL   = 'Year';
TB_CASES_COL  = 'TBCases_No__';
TB_DEATHS_COL = 'TBDeaths_No__';

PLOT_TB = true;
PLOT_U  = true;

% LOAD TB DATA 

if ~isfile(TB_XLSX)
    error('Excel file not found: %s', TB_XLSX);
end

Ttb = readtable(TB_XLSX, 'Sheet', TB_SHEET);

if ~all(ismember({TB_YEAR_COL,TB_CASES_COL,TB_DEATHS_COL}, Ttb.Properties.VariableNames))
    disp('Available TB columns:'); disp(Ttb.Properties.VariableNames);
    error('TB columns not found. Check column names.');
end

year   = Ttb.(TB_YEAR_COL);
cases  = Ttb.(TB_CASES_COL);
deaths = Ttb.(TB_DEATHS_COL);

ok = ~(isnan(year) | isnan(cases) | isnan(deaths));
year = year(ok); cases = cases(ok); deaths = deaths(ok);

[year, idx] = sort(year,'ascend');
cases  = cases(idx);
deaths = deaths(idx);

year0 = year(1);
tTB   = year - year0;   % years since first TB year

% LOAD "SNP" DATA AS u(t) 
USE_U = true;

Tsnp = readtable(SNP_XLSX);           % col1=time_days, col2=u_obs
tU   = Tsnp{:,1} / 365.25;            % days -> years
uObs = Tsnp{:,2};

ok = ~(isnan(tU) | isnan(uObs));
tU   = tU(ok);
uObs = uObs(ok);

[tU, iu] = sort(tU,'ascend');
uObs = uObs(iu);

tU   = tU(:) + 42;
uObs = uObs(:);

% FIXED PARAMETERS 


fixed.beta0  = 1e-8;
fixed.gamma0 = 0.05;

fixed.Lambda = 2285770;
fixed.mu     = 0.01;

fixed.S0 = 160000000;
fixed.E0 = 1105930;
fixed.I0 = 1357440;
fixed.T0 = 11273;
fixed.R0 = 10667;
fixed.u0 = 0.5301;

%PARAMETERS TO ESTIMATE

% p = [beta1, eta, gamma1, k1, k2, rho, nu1, nu2, phi, psi, sigma ]




% p0 = [ Lambda0, mu0, 0.8, 0.2, 0.5, 0.03, 0.10, 0.01, 0.02, 0.02, 5.0, 5.0, 0.5, ...
%        1.6e8, 2e5, 5e4, 1e4, 1e4, 0.1 ];

% p0 = [2285714.30611877	0.00500018854742979	4.14725823061243	0.0138885164183705...
%     0.000100720030654240	0.192195080817150	4.13487834408965e-05	0.0446576359645086...
%     0.375979232473355	1.00008637412720e-06	1.26862279345379	7.80405035053311...
%     49.1619359419427	159999999.999541	200000.284385271	50002.7353276198...
%     10000.0415596666	10000.1052652192	2.22224010472065];

% p0 = [2285714.30617797	0.00500131829739108	5.40421522065058	0.0204185755073153...
%     0.000120826634531566	0.312991633402934	2.23534702352023e-05	0.524084000311702...
%     0.436469474228225	5.99513556083089e-05	2.12326197331607	7.92371537930126...
%     48.3832604504476	159999999.999540	400000.292250233	50002.8611111287...
%     10000.0417206396	10000.1053358160	3.51276358021145];

% p0 = [2285714.30660571	0.00505820847454750	 .2858849844213	0.0210180194679015...
%     0.0114686126283032	1.45833837273506	0.0109275338025569	0.239025805358038...
%     0.386248003693666	6.69513027607796e-05	7.58837867544101	8.91354788655079...
%     49.8446041968823	159999999.999528	800000.293934066	50002.8760165333...
%     10000.0238570520	10000.0785030764	0.00423396606784616];
% 
% p0 = [2285714.32003144	0.00500002666964614	0.44372254758520	0.00746328714190904...
%     0.000110193179745368	0.103221003330996	1.03500019701491e-06	0.739203940782328...
%     0.396639011533802	1.00001478381018e-06	49.2959109111136	7.68273251855140...
%     45.5693904287847	159999999.999023	999999.613893677	50063.6969132030...
%     10000.1388727509	10000.0910060284	0.00104346553070399];

% p0 = [2285769.95435237	0.00500002699677017	0.0544004180925755	0.00100840889774142...
%     0.0226103864096650	0.0242853997062759	0.0376608119280363	0.0357758700112947...
%     0.0134538220072362	0.000241944382627766	29.4146213624976	9.60755826519326...
%     17.7241899532332	159999995.502437	1105929.78172209	1357435.99667242...
%     11272.2345250681	10666.6417244958	2.68615134898077];


% p = [ Lambda, mu, beta1, eta, gamma1, k1, k2, rho, nu1, nu2, phi, psi, sigma, S0, E0, I0, T0, R0, u0 ]
% p0 = [2285769.95435319	0.00500013464524868	0.0510450604856495	0.00100085113995869...
%     0.0244402118260063	0.0242266033068794	0.0359121671383183	0.207077657130771...
%     0.0134596189592497	0.000231679705902420	29.4019332022489	9.19466685275392...
%     18.7681451946397	159999995.502437	1105929.78172309	1357435.99667643...
%     11272.2345387569	10666.6417853492	2.46388665451160];
%best fit parameters do far
% p0 = [2285769.95631667	0.0113633693922318	0.0813021120873683	0.000317537303616548...
%     0.0113507095873116	0.0177377755817395	0.0414772369157721	1.28791871444842...
%     0.0133545785062180	0.000383440770628327	18.2673776235227	8.79721486911257...
%     23.7346919185311	159999995.502424	1105929.74966480	1357435.89147881...
%     11272.6878812478	10667.0873601190	0.00896074202220696];
% 
% p0 = [2285769.95631837	0.0100001528470764	0.0998033966878562	0.0100000325969245...
%     0.0536288935919844	0.0283388831749377	0.0323018782577800	0.789315506935475...
%     0.0150389933933147	1.00174301727066e-06	18.3371682740995	9.39240921045734...
%     21.4940176481469	159999995.502424	1105929.74839385	1357435.89366570...
%     11272.6667718988	10667.0880970334	0.530126232986161];


p0 = [0.0998033966878562 0.0100000325969245 0.0536288935919844 0.0283388831749377 ...
0.0323018782577800 0.789315506935475 0.0150389933933147 1.00174301727066e-06 18.3371682740995 ...
9.39240921045734 21.4940176481469 ];

% Bounds 
% lb = [ 1e6,   1/100, 1e-6,  1e-2,  1e-4,  1e-6,  1e-6,  1e-6,  1e-6,  1e-6, ...
%        0.2,   0.2,   1e-3, 1e4,  1e1,   1e1,   1e1,   1e1,   -5 ];
% 
% ub = [ 1e10,  1/20, 50.0,  5.0,   5.0,   5.0,   5.0,   2.0,   2.0,   2.0, ...
%        50.0,  50.0,  50.0, 1e9, 1e8,   1e8,   1e8,   1e8,    5 ];

lb = [1e-6 1e-2 1e-4 1e-6 1e-6 1e-6 1e-6 1e-6 0.2 0.2 1e-3];

ub = [50 5 5 5 5 2 2 2 50 50 50];


%WEIGHTS 
w1 = 5.0;  % cases
w2 = 10.0;  % deaths
w3 = 1.0;  % u(t)

%OPTIM OPTIONS 
opts = optimoptions('fmincon', ...
    'Display','off', ...
    'Algorithm','interior-point', ...
    'MaxFunctionEvaluations',2e5, ...
    'MaxIterations',2e4, ...
    'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

% FIT 
obj  = @(p) obj_joint(p, fixed, tTB, cases, deaths, tU, uObs, w1, w2, w3);
pHat = fmincon(obj, p0, [], [], [], [], lb, ub, [], opts);

%disp('===== JOINT FIT RESULTS (y1,y2,u), estimating S0 =====');
disp('===== JOINT FIT RESULTS (fixed Lambda, mu, and initial conditions) =====');
format long g
disp(pHat(:).');

% SIM + PLOTS 
[y1hat, y2hat, yearU, uHatU] = sim_model(pHat, fixed, tTB, tU, year0);




if PLOT_TB
    %---------------------------
    % Figure 1: TB Incidence
    %---------------------------
    figure('Color','w','Position',[100 100 900 600]);
    plot(year, cases, 'ko', ...
        'MarkerSize', 6, ...
        'MarkerFaceColor', 'k', ...
        'LineWidth', 1.0); 
    hold on;
    plot(year, y1hat, '-', ...
        'LineWidth', 2.5);

    xlabel('Year', 'FontSize', 18, 'FontWeight', 'bold');
    ylabel('Annual TB incidence', 'FontSize', 18, 'FontWeight', 'bold');
    title('Model fit to tuberculosis incidence data', ...
        'FontSize', 18, 'FontWeight', 'bold');

    legend({'Data','Model fit'}, ...
        'Location','northeast', ...
        'FontSize', 18, ...
        'Box','off');

    ax = gca;
    ax.FontSize = 18;
    ax.LineWidth = 1.8;
    ax.Box = 'off';
    ax.TickDir = 'out';
    grid on;
    ax.TickDir = 'out';
    ax.TickLength = [0.025 0.025];


    % Optional: save high-quality figure
    exportgraphics(gcf,'TB_incidence_fit.png','Resolution',300);


    %---------------------------
    % Figure 2: TB Mortality
    %---------------------------
    figure('Color','w','Position',[150 150 900 600]);
    plot(year, deaths, 'ko', ...
        'MarkerSize', 6, ...
        'MarkerFaceColor', 'k', ...
        'LineWidth', 1.0); 
    hold on;
    plot(year, y2hat, '-', ...
        'LineWidth', 2.5);

    xlabel('Year', 'FontSize', 18, 'FontWeight', 'bold');
    ylabel('Annual TB mortality', 'FontSize', 18, 'FontWeight', 'bold');
    title('Model fit to tuberculosis mortality data', ...
        'FontSize', 18, 'FontWeight', 'bold');

    legend({'Data','Model fit'}, ...
        'Location','northeast', ...
        'FontSize', 18, ...
        'Box','off');

    ax = gca;
    ax.FontSize = 18;
    ax.LineWidth = 1.8;
    ax.Box = 'off';
    ax.TickDir = 'out';
    grid on;
    ax.TickLength = [0.025 0.025];

    exportgraphics(gcf,'TB_mortality_fit.png','Resolution',300);
end

if PLOT_U && USE_U
    %---------------------------
    % Figure 3: Genetic divergence
    %---------------------------
    figure('Color','w','Position',[200 200 900 600]);
    yearU = year0 + tU;

    plot(yearU, uObs, 'ko', ...
        'MarkerSize', 6, ...
        'MarkerFaceColor', 'k', ...
        'LineWidth', 1.0); 
    hold on;
    plot(yearU, uHatU, '-', ...
        'LineWidth', 2.5);

    xlabel('Year', 'FontSize', 18, 'FontWeight', 'bold');
    ylabel('Genetic divergence, u(t)', 'FontSize', 18, 'FontWeight', 'bold');
    title('Model fit to SNP-based pathogen divergence data', ...
        'FontSize', 18, 'FontWeight', 'bold');

    legend({'Data','Model fit'}, ...
        'Location','northwest', ...
        'FontSize', 18, ...
        'Box','off');

    ax = gca;
    ax.FontSize = 18;
    ax.LineWidth = 1.8;
    ax.Box = 'off';
    ax.TickDir = 'out';
    grid on;
    ax.TickLength = [0.025 0.025];

    exportgraphics(gcf,'TB_genetic_fit.png','Resolution',300);
end
% FUNCTIONS 

function J = obj_joint(p, fixed, tTB, cases, deaths, tU, uObs, w1, w2, w3)
    [y1hat, y2hat, ~, uHatU] = sim_model(p, fixed, tTB, tU, NaN);

    r1 = log(y1hat + 1) - log(cases(:)  + 1);
    r2 = log(y2hat + 1) - log(deaths(:) + 1);

    if any(~isfinite(r1)) || any(~isfinite(r2))
        J = 1e50; return;
    end

    J = w1*sum(r1.^2) + w2*sum(r2.^2);

    s = std(uObs); if s <= 0, s = 1; end
    r3 = (uHatU - uObs(:)) / s;

    if any(~isfinite(r3))
        J = 1e50; return;
    end

    J = J + w3*sum(r3.^2);
    if ~isfinite(J), J = 1e50; end
end

function [y1hat, y2hat, yearU, uHatU] = sim_model(p, fixed, tTB, tU, year0)
    par = fixed;

    
    % p = [ beta1, eta, gamma1, k1, k2, rho, nu1, nu2, phi, psi, sigma ]
    par.Lambda = fixed.Lambda;
    par.mu     = fixed.mu;
    
    par.beta1  = p(1);
    par.eta    = p(2);
    par.gamma1 = p(3);
    
    par.k1     = p(4);
    par.k2     = p(5);
    par.rho    = p(6);
    
    par.nu1    = p(7);
    par.nu2    = p(8);
    
    par.phi    = p(9);
    par.psi    = p(10);
    par.sigma  = p(11);
    
    S0 = fixed.S0;
    E0 = fixed.E0;
    I0 = fixed.I0;
    T0 = fixed.T0;
    R0 = fixed.R0;
    u0 = fixed.u0;

   

    x0 = [S0; E0; I0; T0; R0; u0];

    tMax = max([tTB(:); tU(:); 0]);
    rhs  = @(t,x) rhs_full(t, x, par);

    oopt = odeset('RelTol',1e-7,'AbsTol',1e-9);
    [tSol, xSol] = ode15s(rhs, [0 tMax], x0, oopt);

    [tSolU, iu] = unique(tSol);
    xSolU = xSol(iu,:);

    xTB = interp1(tSolU, xSolU, tTB, 'pchip', 'extrap');
    xTB = max(xTB, 0);

    E = xTB(:,2);
    I = xTB(:,3);
    T = xTB(:,4);

    y1hat = max(par.k1*E + par.k2*I,0);
    y2hat = max(par.nu1*I + par.nu2*T,0);

    if isempty(tU)
        uHatU = [];
        yearU = [];
    else
        xU = interp1(tSolU, xSolU, tU, 'pchip', 'extrap');
        uHatU = xU(:,6);

        if isfinite(year0)
            yearU = year0 + tU;
        else
            yearU = tU;
        end
    end
end

function dx = rhs_full(~, x, par)
    S=x(1); E=x(2); I=x(3); T=x(4); R=x(5); u=x(6);
    N = S+E+I+T+R;

    if ~(isfinite(N)) || N <= 0
        dx = zeros(6,1); return;
    end

    beta2  = par.beta0  * exp(-(u.^2)/(2*par.phi^2));
    gamma2 = par.gamma0 * exp(-(u.^2)/(2*par.psi^2));

    dS = par.Lambda ...
       - par.beta1*(S*I/N) - beta2*(S*T/N) ...
       - par.mu*S + par.rho*R;

    dE = par.beta1*(S*I/N) + beta2*(S*T/N) ...
       - (par.mu + par.eta + par.k1)*E;

    dI = par.eta*E ...
       - (par.mu + par.gamma1 + par.k2 + par.nu1)*I;

    dT = par.k1*E + par.k2*I ...
       - (par.mu + gamma2 + par.nu2)*T;

    dR = par.gamma1*I + gamma2*T ...
       - (par.mu + par.rho)*R;

    beta2prime  = -(u/(par.phi^2)) * beta2;
    gamma2prime = -(u/(par.psi^2)) * gamma2;

    denomE = (par.mu + par.eta + par.k1);
    denomI = (par.mu + par.gamma1 + par.k2 + par.nu1);

    p1 = par.eta / denomE;
    p2 = par.k2  / denomI;
    p3 = par.k1  / denomE;
    q2 = par.beta1 / denomI;

    du = (par.sigma^2) * ( ...
            (p1*p2) * beta2prime * (S/N) ...
          + (p3)    * beta2prime * (S/N) ...
          + (p1*q2) * gamma2prime * (S/N) ...
          - gamma2prime );

    dx = [dS; dE; dI; dT; dR; du];
end
