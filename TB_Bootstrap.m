% TB_Bootstrap.m

% Parametric bootstrap uncertainty analysis for the TB epi-evolutionary model
% with nu2 = 0, rho fixed, and sigma fixed.
%

% Estimated parameters:
%   beta1, eta, gamma1, k1, k2, nu1, phi, psi
%

% This file contains BOOTSTRAP analysis only.
% Virtual-epidemic analysis should be kept in a separate script.
% -------------------------------------------------------------------------

clear;
close all;
clc;


M = 1000;
rng(1);

RUN_BOOTSTRAP = true;


EXISTING_RESULTS_FILE = 'TB_bootstrap_results_nu2_rho_sigma_fixed.mat';

% One permanent results folder
results_dir = fullfile(pwd,'TB_Bootstrap');

if ~isfolder(results_dir)
    mkdir(results_dir);
end

fprintf('Bootstrap results directory:\n%s\n\n',results_dir);

%  OPTION A: LOAD THE COMPLETED BOOTSTRAP

if ~RUN_BOOTSTRAP

    if ~isfile(EXISTING_RESULTS_FILE)
        error(['Existing bootstrap file was not found:\n%s\n\n' ...
               'Either correct EXISTING_RESULTS_FILE or set RUN_BOOTSTRAP=true.'], ...
               EXISTING_RESULTS_FILE);
    end

    fprintf('Loading completed bootstrap results...\n%s\n\n', ...
        EXISTING_RESULTS_FILE);

    S = load(EXISTING_RESULTS_FILE);

    % Load variables needed for summaries and figures.
    estimated_params = S.estimated_params;
    Sim_Incidence    = S.Sim_Incidence;
    Sim_Mortality    = S.Sim_Mortality;
    Sim_Trait        = S.Sim_Trait;

    baseline_incidence = S.baseline_incidence(:);
    baseline_mortality = S.baseline_mortality(:);
    baseline_trait     = S.baseline_trait(:);
    baseline_params    = S.baseline_params(:);

    param_names = S.param_names;
    fixed       = S.fixed;
    lb          = S.lb;
    ub          = S.ub;

    year   = S.year(:);
    yearU  = S.yearU(:);
    tTB    = S.tTB(:);
    tU     = S.tU(:);
    cases  = S.cases(:);
    deaths = S.deaths(:);
    uObs   = S.uObs(:);

    w1 = S.w1;
    w2 = S.w2;
    w3 = S.w3;

    sd_incidence = S.sd_incidence;
    sd_mortality = S.sd_mortality;
    sd_trait     = S.sd_trait;

    if isfield(S,'M')
        M = S.M;
    else
        M = size(estimated_params,1);
    end

    nSuccessful = size(estimated_params,1);
    nFailed = M - nSuccessful;

    if isfield(S,'elapsed_hours')
        elapsed_hours = S.elapsed_hours;
    else
        elapsed_hours = NaN;
    end

    fprintf('Loaded %d successful bootstrap fits.\n',nSuccessful);
    fprintf('No bootstrap refitting will be performed.\n\n');


%  OPTION B: RUN THE FULL BOOTSTRAP

else

    % DATA FILE SETTINGS

    TB_XLSX  = 'Tuberculosis_US_Data_1953_2023.xlsx';
    SNP_XLSX = 'SNP.xlsx';

    TB_SHEET      = 1;
    TB_YEAR_COL   = 'Year';
    TB_CASES_COL  = 'TBCases_No__';
    TB_DEATHS_COL = 'TBDeaths_No__';

    % FIXED PARAMETERS

    fixed.beta0  = 1e-8;
    fixed.gamma0 = 0.05;

    fixed.rho    = 0.731510534494848;
    fixed.sigma  = 31.5492891992077;

    fixed.Lambda = 2285770;
    fixed.mu     = 0.01;
    fixed.nu2    = 0;

    fixed.S0 = 160000000;
    fixed.E0 = 1105930;
    fixed.I0 = 1357440;
    fixed.T0 = 11273;
    fixed.R0 = 10667;
    fixed.u0 = 0.5301;

    
   
   

    % BASELINE FITTED PARAMETERS
    % p = [beta1 eta gamma1 k1 k2 nu1 phi psi]

    param_names = {'\beta_1','\eta','\gamma_1', ...
                   'k_1','k_2','\nu_1','\phi', '\psi'};

  
    % [beta1 eta gamma1 k1 k2 nu1 phi psi]

% baseline_params = [ ...
%     0.0999085987841926 ...   % beta1
%     0.0100000002627509 ...   % eta
%     0.0536028289998788 ...   % gamma1
%     0.0282986179780811 ...   % k1
%     0.0323456825442313 ...   % k2
%     0.0150435786488887 ...   % nu1
%     16.7289268674664   ...   % phi
%     7.8028370690894 ];       % psi

% Refitted parameters after fixing nu2 = 0, rho, and sigma
% [beta1 eta gamma1 k1 k2 nu1 phi psi]

baseline_params  = [ ...
    0.0998964203221591 ...   % beta1
    0.0100000002627830 ...   % eta
    0.0536014357560684 ...   % gamma1
    0.0282982587763438 ...   % k1
    0.0323454060302591 ...   % k2
    0.0150436984635254 ...   % nu1
    16.7289265204804   ...   % phi
    7.80283748088436 ];      % psi

    nParams = numel(baseline_params);

    % PARAMETER BOUNDS

    lb = [ ...
    1e-6 ...   % beta1
    1e-2 ...   % eta
    1e-4 ...   % gamma1
    1e-6 ...   % k1
    1e-6 ...   % k2
    1e-6 ...   % nu1
    0.2  ...   % phi
    0.2 ];     % psi

    ub = [ ...
    50 ...     % beta1
    5 ...      % eta
    5 ...      % gamma1
    5 ...      % k1
    5 ...      % k2
    2 ...      % nu1
    50 ...     % phi
    50 ];      % psi

    if numel(lb) ~= nParams || numel(ub) ~= nParams
        error('Bounds must have the same length as baseline_params.');
    end

    % OBJECTIVE FUNCTION WEIGHTS

    w1 = 5;
    w2 = 10;
    w3 = 1;

    % LOAD OBSERVED TB DATA

    if ~isfile(TB_XLSX)
        error('TB data file not found: %s',TB_XLSX);
    end

    Ttb = readtable(TB_XLSX,'Sheet',TB_SHEET);

    required_columns = {TB_YEAR_COL,TB_CASES_COL,TB_DEATHS_COL};

    if ~all(ismember(required_columns,Ttb.Properties.VariableNames))
        disp('Available TB columns:');
        disp(Ttb.Properties.VariableNames);
        error('Required TB data columns were not found.');
    end

    year   = Ttb.(TB_YEAR_COL);
    cases  = Ttb.(TB_CASES_COL);
    deaths = Ttb.(TB_DEATHS_COL);

    valid_tb = isfinite(year) & isfinite(cases) & isfinite(deaths);

    year   = year(valid_tb);
    cases  = cases(valid_tb);
    deaths = deaths(valid_tb);

    [year,idx] = sort(year,'ascend');
    cases  = cases(idx);
    deaths = deaths(idx);

    year   = year(:);
    cases  = cases(:);
    deaths = deaths(:);

    year0 = year(1);
    tTB   = year-year0;

    % LOAD OBSERVED SNP DATA

    if ~isfile(SNP_XLSX)
        error('SNP data file not found: %s',SNP_XLSX);
    end

    Tsnp = readtable(SNP_XLSX);

    tU   = Tsnp{:,1}/365.25;
    uObs = Tsnp{:,2};

    valid_snp = isfinite(tU) & isfinite(uObs);
    tU   = tU(valid_snp);
    uObs = uObs(valid_snp);

    [tU,idx] = sort(tU,'ascend');
    uObs = uObs(idx);

    % Align SNP data with TB calendar scale.
    tU = tU + 42;

    tU   = tU(:);
    uObs = uObs(:);
    yearU = year0+tU;

    % FIXED SNP SCALE FOR OBJECTIVE

    trait_scale = std(uObs);

    if ~isfinite(trait_scale) || trait_scale <= 0
        trait_scale = 1;
    end

    fprintf('Fixed SNP objective scale = %.6g\n',trait_scale);
    fprintf('Number of TB observations  : %d\n',numel(tTB));
    fprintf('Number of SNP observations : %d\n',numel(tU));
    fprintf('Number of fitted parameters : %d\n\n',nParams);

    % BASELINE MODEL SIMULATION

    [baseline_incidence,baseline_mortality,~,baseline_trait] = ...
        sim_model(baseline_params,fixed,tTB,tU,year0);

    baseline_incidence = baseline_incidence(:);
    baseline_mortality = baseline_mortality(:);
    baseline_trait     = baseline_trait(:);

    % ESTIMATE RELATIVE RESIDUAL NOISE

    res_incidence = cases  - baseline_incidence;
    res_mortality = deaths - baseline_mortality;
    res_trait     = uObs   - baseline_trait;

    sd_incidence = std( ...
        res_incidence ./baseline_incidence,'omitnan');

    sd_mortality = std( ...
        res_mortality ./baseline_mortality,'omitnan');

    sd_trait = std( ...
        res_trait ./ baseline_trait,'omitnan');

    if ~isfinite(sd_incidence) || sd_incidence <= 0
        error('Invalid incidence residual standard deviation.');
    end

    if ~isfinite(sd_mortality) || sd_mortality <= 0
        error('Invalid mortality residual standard deviation.');
    end

    if ~isfinite(sd_trait) || sd_trait <= 0
        error('Invalid trait residual standard deviation.');
    end

    fprintf('Estimated relative residual noise:\n');
    fprintf('Incidence : %.6f (%.2f%%)\n',sd_incidence,100*sd_incidence);
    fprintf('Mortality : %.6f (%.2f%%)\n',sd_mortality,100*sd_mortality);
    fprintf('Trait     : %.6f (%.2f%%)\n\n',sd_trait,100*sd_trait);

    % BASELINE OBJECTIVE

    J_baseline = obj_joint_bootstrap( ...
        baseline_params,fixed,tTB,cases,deaths,tU,uObs, ...
        w1,w2,w3,trait_scale);

    fprintf('Baseline objective = %.12g\n',J_baseline);

    if ~isfinite(J_baseline)
        error('Baseline objective is not finite.');
    end

    % OPTIMIZATION OPTIONS

    opts = optimoptions('fmincon', ...
        'Display','off', ...
        'Algorithm','interior-point', ...
        'MaxFunctionEvaluations',2e5, ...
        'MaxIterations',2e4, ...
        'StepTolerance',1e-10, ...
        'OptimalityTolerance',1e-9, ...
        'UseParallel',false);



    % ZERO-NOISE RECOVERY TEST

    fprintf('\n===== ZERO-NOISE RECOVERY TEST =====\n');

    obj_zero = @(p)obj_joint_bootstrap( ...
        p,fixed,tTB,baseline_incidence,baseline_mortality, ...
        tU,baseline_trait,w1,w2,w3,trait_scale);

    J_zero_start = obj_zero(baseline_params);

    fprintf('Objective at baseline parameters = %.12g\n',J_zero_start);

    opts_zero = optimoptions('fmincon', ...
        'Display','iter', ...
        'Algorithm','interior-point', ...
        'MaxFunctionEvaluations',5e4, ...
        'MaxIterations',5e3, ...
        'StepTolerance',1e-10, ...
        'OptimalityTolerance',1e-8, ...
        'UseParallel',false);

    [p_zero,J_zero,exit_zero] = fmincon( ...
        obj_zero,baseline_params,[],[],[],[],lb,ub,[],opts_zero);

    fprintf('Exit flag = %d\n',exit_zero);
    fprintf('Final objective = %.12g\n',J_zero);

    fprintf('\nBaseline parameters:\n');
    disp(baseline_params(:).');

    fprintf('Recovered parameters:\n');
    disp(p_zero(:).');

    % PREALLOCATE BOOTSTRAP STORAGE

    nTB = numel(tTB);
    nU  = numel(tU);

    all_params     = NaN(M,nParams);
    Sim_Incidence  = NaN(M,nTB);
    Sim_Mortality  = NaN(M,nTB);
    Sim_Trait      = NaN(M,nU);
    exitflags      = NaN(M,1);
    objective_vals = NaN(M,1);

    % START PARALLEL POOL

    pool = gcp('nocreate');

    if ~isempty(pool)
        delete(pool);
    end

    parpool('Processes');

    fprintf('\nRunning %d TB bootstrap replicates...\n',M);
    tic;

    % BOOTSTRAP LOOP

    parfor i = 1:M

        synth_incidence = add_relative_error( ...
            baseline_incidence,sd_incidence,true);

        synth_mortality = add_relative_error( ...
            baseline_mortality,sd_mortality,true);

        synth_trait = add_relative_error( ...
            baseline_trait,sd_trait,false);

        objfun = @(p)obj_joint_bootstrap( ...
            p,fixed,tTB,synth_incidence,synth_mortality, ...
            tU,synth_trait,w1,w2,w3,trait_scale);

        try
            [fit_params,J,exitflag] = fmincon( ...
                objfun,baseline_params,[],[],[],[],lb,ub,[],opts);

            [inc_fit,mort_fit,~,trait_fit] = ...
                sim_model(fit_params,fixed,tTB,tU,year0);

           if exitflag > 0 && ...
               all(isfinite(fit_params)) && ...
               all(isfinite(inc_fit)) && ...
               all(isfinite(mort_fit)) && ...
               all(isfinite(trait_fit))
            
                all_params(i,:)     = fit_params(:).';
                Sim_Incidence(i,:)  = inc_fit(:).';
                Sim_Mortality(i,:)  = mort_fit(:).';
                Sim_Trait(i,:)      = trait_fit(:).';
            
                exitflags(i)        = exitflag;
                objective_vals(i)   = J;
           end

        catch
            % Failed replicate remains NaN.
        end
    end

    elapsed_hours = toc/3600;

    % IDENTIFY SUCCESSFUL FITS

    valid_idx = ...
        all(isfinite(all_params),2) & ...
        all(isfinite(Sim_Incidence),2) & ...
        all(isfinite(Sim_Mortality),2) & ...
        all(isfinite(Sim_Trait),2);

    nSuccessful = sum(valid_idx);
    nFailed     = M-nSuccessful;

    fprintf('\nBootstrap completed.\n');
    fprintf('Successful fits : %d / %d\n',nSuccessful,M);
    fprintf('Failed fits     : %d / %d\n',nFailed,M);
    fprintf('Acceptance rate : %.2f %%\n',100*nSuccessful/M);
    fprintf('Elapsed time    : %.3f hours\n\n',elapsed_hours);

    if nSuccessful == 0
        error('No successful bootstrap fits were obtained.');
    end

    fprintf('Mean objective  : %.4f\n', ...
        mean(objective_vals(valid_idx),'omitnan'));

    fprintf('Median objective: %.4f\n', ...
        median(objective_vals(valid_idx),'omitnan'));

    % REMOVE FAILED FITS

    estimated_params = all_params(valid_idx,:);
    Sim_Incidence    = Sim_Incidence(valid_idx,:);
    Sim_Mortality    = Sim_Mortality(valid_idx,:);
    Sim_Trait        = Sim_Trait(valid_idx,:);

    successful_exitflags = exitflags(valid_idx);
    successful_objective_vals = objective_vals(valid_idx);

end

%  BOOTSTRAP SUMMARIES
%  This section runs for BOTH a new bootstrap and a loaded bootstrap.

nParams = size(estimated_params,2);

% Recompute intervals directly from the stored successful replicates.
CI_Inc_025 = quantile(Sim_Incidence,0.025,1);
CI_Inc_500 = quantile(Sim_Incidence,0.500,1);
CI_Inc_975 = quantile(Sim_Incidence,0.975,1);

rng(12345);

Pred_Incidence = Sim_Incidence .* ...
    (1 + sd_incidence .* randn(size(Sim_Incidence)));

Pred_Incidence = max(Pred_Incidence,0);

PI_Inc_025 = quantile(Pred_Incidence,0.025,1);
PI_Inc_975 = quantile(Pred_Incidence,0.975,1);

CI_Mort_025 = quantile(Sim_Mortality,0.025,1);
CI_Mort_500 = quantile(Sim_Mortality,0.500,1);
CI_Mort_975 = quantile(Sim_Mortality,0.975,1);

Pred_Mortality = Sim_Mortality .* ...
    (1 + sd_mortality .* randn(size(Sim_Mortality)));

Pred_Mortality = max(Pred_Mortality,0);

PI_Mort_025 = quantile(Pred_Mortality,0.025,1);
PI_Mort_975 = quantile(Pred_Mortality,0.975,1);

CI_Trait_025 = quantile(Sim_Trait,0.025,1);
CI_Trait_500 = quantile(Sim_Trait,0.500,1);
CI_Trait_975 = quantile(Sim_Trait,0.975,1);

Pred_Trait = Sim_Trait .* ...
    (1 + sd_trait .* randn(size(Sim_Trait)));

PI_Trait_025 = quantile(Pred_Trait,0.025,1);
PI_Trait_975 = quantile(Pred_Trait,0.975,1);

Param_CI_025 = quantile(estimated_params,0.025,1);
Param_CI_500 = quantile(estimated_params,0.500,1);
Param_CI_975 = quantile(estimated_params,0.975,1);

Param_Mean = mean(estimated_params,1,'omitnan');
Param_SD   = std(estimated_params,0,1,'omitnan');

fprintf('\n95%% bootstrap confidence bands computed.\n');

% PARAMETER SUMMARY TABLE

Parameter       = param_names(:);
Baseline        = baseline_params(:);
BootstrapMean   = Param_Mean(:);
BootstrapMedian = Param_CI_500(:);
BootstrapSD     = Param_SD(:);
CI_Lower_95     = Param_CI_025(:);
CI_Upper_95     = Param_CI_975(:);

parameter_summary = table( ...
    Parameter,Baseline,BootstrapMean,BootstrapMedian, ...
    BootstrapSD,CI_Lower_95,CI_Upper_95);

fprintf('\n============================================================\n');
fprintf('Bootstrap parameter summary\n');
fprintf('============================================================\n');
disp(parameter_summary);


% RAW PARAMETER ESTIMATES


safe_names = {'beta1','eta','gamma1','k1','k2','nu1','phi','psi'};

bootstrap_parameter_table = array2table( ...
    estimated_params,'VariableNames',safe_names);


% TRAJECTORY CONFIDENCE-BAND TABLES

incidence_interval_table = table( ...
    year(:),baseline_incidence(:),CI_Inc_025(:),CI_Inc_500(:), ...
    CI_Inc_975(:),cases(:), ...
    'VariableNames',{'Year','Baseline','Lower95','Median','Upper95','Observed'});

mortality_interval_table = table( ...
    year(:),baseline_mortality(:),CI_Mort_025(:),CI_Mort_500(:), ...
    CI_Mort_975(:),deaths(:), ...
    'VariableNames',{'Year','Baseline','Lower95','Median','Upper95','Observed'});

trait_interval_table = table( ...
    yearU(:),baseline_trait(:),CI_Trait_025(:),CI_Trait_500(:), ...
    CI_Trait_975(:),uObs(:), ...
    'VariableNames',{'Year','Baseline','Lower95','Median','Upper95','Observed'});


% SAVE COMPLETE BOOTSTRAP MAT FILE


results_file = fullfile(results_dir, ...
    'TB_bootstrap_results_nu2_rho_sigma_fixed.mat');

if RUN_BOOTSTRAP

    save(results_file, ...
        'estimated_params','all_params', ...
        'Sim_Incidence','Sim_Mortality','Sim_Trait', ...
        'CI_Inc_025','CI_Inc_500','CI_Inc_975', ...
        'CI_Mort_025','CI_Mort_500','CI_Mort_975', ...
        'CI_Trait_025','CI_Trait_500','CI_Trait_975', ...
        'Param_CI_025','Param_CI_500','Param_CI_975', ...
        'Param_Mean','Param_SD','parameter_summary', ...
        'baseline_incidence','baseline_mortality','baseline_trait', ...
        'baseline_params','param_names','fixed','lb','ub', ...
        'w1','w2','w3','sd_incidence','sd_mortality','sd_trait', ...
        'year','yearU','tTB','tU','cases','deaths','uObs', ...
        'valid_idx','exitflags','objective_vals', ...
        'successful_exitflags','successful_objective_vals', ...
        'M','nSuccessful','nFailed','elapsed_hours');

    fprintf('New complete bootstrap MAT file saved to:\n%s\n\n',results_file);

else
    if ~strcmpi(EXISTING_RESULTS_FILE,results_file)
        copyfile(EXISTING_RESULTS_FILE,results_file);
    end

    fprintf('Existing complete bootstrap MAT file preserved at:\n%s\n\n', ...
        results_file);
end

%  BOOTSTRAP FIGURES ONLY
fit_color  = [0.00 0.25 0.75];   % dark blue fitted curve
data_color = [0.80 0.12 0.12];   % red observed data
band_color = [0.65 0.80 0.95];   % light blue bootstrap band

% FIGURE 1: TB INCIDENCE + 95% BOOTSTRAP PREDICTION REGION

fig1 = figure('Color','w','Position',[120 155 1100 500]);
hold on;
box on;

hBand = fill([year;flipud(year)], ...
    [PI_Inc_025.';flipud(PI_Inc_975.')], ...
    band_color,'EdgeColor','none','FaceAlpha',0.45);


hFit = plot(year,baseline_incidence,'-', ...
    'Color',fit_color,'LineWidth',3);

hData = scatter(year,cases,42,data_color,'filled', ...
    'MarkerEdgeColor','k');

xlabel('\textbf{Year}','Interpreter','latex','FontSize',22);
ylabel('\textbf{Annual TB incidence}','Interpreter','latex','FontSize',22);
%title('\textbf{TB Incidence with 95\% Bootstrap Confidence Band}', ...
 %   'Interpreter','latex');

legend([hBand,hFit,hData], ...
    {'\textbf{95\% bootstrap prediction region}', ...
     '\textbf{Baseline fitted trajectory}', ...
     '\textbf{Observed incidence}'}, ...
    'Interpreter','latex','Location','northeast','Box','off');

ax = gca;
ax.FontSize = 18;
ax.FontWeight = 'bold';
ax.LineWidth = 1.5;
ax.TickDir = 'out';
ax.XGrid = 'off';
ax.YGrid = 'on';
xlim([min(year) max(year)]);

exportgraphics(fig1, ...
    fullfile(results_dir,'TB_Bootstrap_Incidence_95CI.png'), ...
    'Resolution',300);

% FIGURE 2: TB MORTALITY + 95% BOOTSTRAP CONFIDENCE BAND

fig2 = figure('Color','w','Position',[140 180 1100 500]);
hold on;
box on;

hBand = fill([year;flipud(year)], ...
    [PI_Mort_025.';flipud(PI_Mort_975.')], ...
    band_color,'EdgeColor','none','FaceAlpha',0.45);

hFit = plot(year,baseline_mortality,'-', ...
    'Color',fit_color,'LineWidth',3);

hData = scatter(year,deaths,42,data_color,'filled', ...
    'MarkerEdgeColor','k');

xlabel('\textbf{Year}','Interpreter','latex');
ylabel('\textbf{Annual TB mortality}','Interpreter','latex');
% title('\textbf{TB Mortality with 95\% Bootstrap Confidence Band}', ...
%     'Interpreter','latex');

legend([hBand,hFit,hData], ...
    {'\textbf{95\% bootstrap prediction region}', ...
     '\textbf{Baseline fitted trajectory}', ...
     '\textbf{Observed mortality}'}, ...
    'Interpreter','latex','Location','northeast','Box','off');

ax = gca;
ax.FontSize = 13;
ax.FontWeight = 'bold';
ax.LineWidth = 1.5;
ax.TickDir = 'out';
ax.XGrid = 'off';
ax.YGrid = 'on';
xlim([min(year) max(year)]);

exportgraphics(fig2, ...
    fullfile(results_dir,'TB_Bootstrap_Mortality_95CI.png'), ...
    'Resolution',300);

% FIGURE 3: GENETIC DIVERGENCE + 95% BOOTSTRAP CONFIDENCE BAND

fig3 = figure('Color','w','Position',[160 205 1100 500]);
hold on;
box on;

hBand = fill([yearU;flipud(yearU)], ...
    [PI_Trait_025.';flipud(PI_Trait_975.')], ...
    band_color,'EdgeColor','none','FaceAlpha',0.45);

hFit = plot(yearU,baseline_trait,'-', ...
    'Color',fit_color,'LineWidth',3);

hData = scatter(yearU,uObs,42,data_color,'filled', ...
    'MarkerEdgeColor','k');

xlabel('\textbf{Year}','Interpreter','latex');
ylabel('\textbf{Genetic divergence $u(t)$}','Interpreter','latex');
% title('\textbf{Genetic Divergence with 95\% Bootstrap Confidence Band}', ...
%     'Interpreter','latex');

legend([hBand,hFit,hData], ...
    {'\textbf{95\% bootstrap prediction region}', ...
     '\textbf{Baseline fitted trajectory}', ...
     '\textbf{Observed SNP data}'}, ...
    'Interpreter','latex','Location','best','Box','off');

ax = gca;
ax.FontSize = 13;
ax.FontWeight = 'bold';
ax.LineWidth = 1.5;
ax.TickDir = 'out';
ax.XGrid = 'off';
ax.YGrid = 'on';
xlim([min(yearU) max(yearU)]);

exportgraphics(gcf, ...
    fullfile(results_dir,'TB_SNP_bootstrap_prediction_region.png'), ...
    'Resolution',300);

% FIGURE 4: BOOTSTRAP PARAMETER DISTRIBUTIONS

% LOAD SAVED BOOTSTRAP RESULTS

results_dir = fullfile(pwd,'TB_Bootstrap');

S = load(fullfile(results_dir, ...
    'TB_bootstrap_results_nu2_rho_sigma_fixed.mat'));

estimated_params = S.estimated_params;
baseline_params  = S.baseline_params;

param_names = { ...
    '\beta_1', ...
    '\eta', ...
    '\gamma_1', ...
    'k_1', ...
    'k_2', ...
    '\nu_1', ...
    '\phi', ...
    '\psi'};

nParams = length(param_names);

fig4 = figure('Color','w','Position',[100 100 1500 800]);

tiledlayout(2,4, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for j = 1:nParams

    nexttile;

    values = estimated_params(:,j);
    values = values(isfinite(values));

    % Bootstrap parameter distribution
    histogram(values,40, ...
        'Normalization','pdf', ...
        'FaceColor',[0 0.4470 0.7410], ...
        'EdgeColor','k');

    hold on;

    % Fitted parameter value
    xline(baseline_params(j), ...
        'r-', ...
        'LineWidth',2.2);

    xlabel(['$',param_names{j},'$'], ...
        'Interpreter','latex', ...
        'FontSize',12);

    ylabel('Probability Density');

    grid on;

    ax = gca;
    ax.FontSize = 11;
    ax.LineWidth = 1.2;

end

exportgraphics(fig4, ...
    fullfile(results_dir, ...
    'TB_Bootstrap_Parameter_Histograms.png'), ...
    'Resolution',300);

% PRINT DETAILED PARAMETER SUMMARY

fprintf('\nBootstrap parameter summary:\n');
fprintf('Parameter\tMean\tMedian\t95%% CI\tSkewness\n');

for j = 1:nParams

    values = estimated_params(:,j);

    fprintf('%s\t%.6g\t%.6g\t[%.6g, %.6g]\t%.3f\n', ...
        param_names{j}, ...
        mean(values,'omitnan'), ...
        median(values,'omitnan'), ...
        quantile(values,0.025), ...
        quantile(values,0.975), ...
        skewness(values));
end

% SIMPLE BOUNDARY DIAGNOSTICS FOR ETA AND PHI

if nParams >= 7

    eta_vals = estimated_params(:,2);
    phi_vals = estimated_params(:,7);

    tol_eta = max(1e-10,1e-8*max(1,abs(lb(2))));
    n_eta_lower = sum(abs(eta_vals-lb(2)) <= tol_eta);

    fprintf('\nBoundary diagnostic for eta:\n');
    fprintf('Lower bound = %.10g\n',lb(2));
    fprintf('Minimum     = %.10g\n',min(eta_vals));
    fprintf('At/near lower bound = %d / %d (%.2f%%)\n', ...
        n_eta_lower,numel(eta_vals),100*n_eta_lower/numel(eta_vals));

    phi_sorted = sort(phi_vals);

    fprintf('\nDiagnostic for phi:\n');
    fprintf('Lower bound = %.10g\n',lb(7));
    fprintf('Minimum     = %.10g\n',min(phi_vals));
    fprintf('Maximum     = %.10g\n',max(phi_vals));
    fprintf('10 smallest phi estimates:\n');
    disp(phi_sorted(1:min(10,numel(phi_sorted))).');
end

fprintf('\nAll bootstrap tables and figures were saved to:\n%s\n',results_dir);
fprintf('\nTB bootstrap analysis complete.\n');

%  LOCAL FUNCTION: MULTIPLICATIVE RELATIVE NOISE

function synthetic_data = add_relative_error(model_data,relative_sd,nonnegative)

    model_data = model_data(:);

    synthetic_data = model_data + ...
        relative_sd .* model_data .* randn(size(model_data));

    if nonnegative

        negative_idx = synthetic_data < 0;

        while any(negative_idx)

            synthetic_data(negative_idx) = ...
                model_data(negative_idx) + ...
                relative_sd .* model_data(negative_idx) .* ...
                randn(sum(negative_idx),1);

            negative_idx = synthetic_data < 0;

        end
    end
end

%  LOCAL FUNCTION: BOOTSTRAP OBJECTIVE

function J = obj_joint_bootstrap( ...
    p,fixed,tTB,incidence_data,mortality_data, ...
    tU,trait_data,w1,w2,w3,trait_scale)

    try
        [inc_hat,mort_hat,~,trait_hat] = ...
            sim_model(p,fixed,tTB,tU,NaN);
    catch
        J = 1e50;
        return;
    end

    r1 = log(inc_hat+1)-log(incidence_data(:)+1);
    r2 = log(mort_hat+1)-log(mortality_data(:)+1);

    if any(~isfinite(r1)) || any(~isfinite(r2))
        J = 1e50;
        return;
    end

    r3 = (trait_hat-trait_data(:))/trait_scale;

    if any(~isfinite(r3))
        J = 1e50;
        return;
    end

    J = w1*sum(r1.^2) + ...
        w2*sum(r2.^2) + ...
        w3*sum(r3.^2);

    if ~isfinite(J)
        J = 1e50;
    end
end

%  LOCAL FUNCTION: SIMULATE REDUCED TB MODEL

function [y1hat,y2hat,yearU,uHatU] = ...
    sim_model(p,fixed,tTB,tU,year0)

    p = p(:);

    if numel(p) ~= 8
        error('The parameter vector must contain 8 parameters.');
    end

    par = fixed;

    par.beta1  = p(1);
    par.eta    = p(2);
    par.gamma1 = p(3);
    par.k1     = p(4);
    par.k2     = p(5);
    par.nu1    = p(6);
    par.phi    = p(7);
    par.psi    = p(8);

    par.rho   = fixed.rho;
    par.sigma = fixed.sigma;

    x0 = [fixed.S0;fixed.E0;fixed.I0; ...
          fixed.T0;fixed.R0;fixed.u0];

    tMax = max([tTB(:);tU(:);0]);

    rhs = @(t,x)rhs_full(t,x,par);

    options = odeset('RelTol',1e-7,'AbsTol',1e-9);

    [tSol,xSol] = ode15s(rhs,[0 tMax],x0,options);

    [tSol,idx] = unique(tSol);
    xSol = xSol(idx,:);

    xTB = interp1(tSol,xSol,tTB,'pchip','extrap');
    xTB = max(xTB,0);

    E = xTB(:,2);
    I = xTB(:,3);

    y1hat = max(par.k1*E+par.k2*I,0);
    y2hat = max(par.nu1*I,0);

    if isempty(tU)
        uHatU = [];
        yearU = [];
    else
        xU = interp1(tSol,xSol,tU,'pchip','extrap');
        uHatU = xU(:,6);

        if isfinite(year0)
            yearU = year0+tU;
        else
            yearU = tU;
        end
    end
end

%  LOCAL FUNCTION: REDUCED TB ODE SYSTEM

function dx = rhs_full(~,x,par)

    S = x(1);
    E = x(2);
    I = x(3);
    T = x(4);
    R = x(5);
    u = x(6);

    N = S+E+I+T+R;

    if ~isfinite(N) || N <= 0
        dx = zeros(6,1);
        return;
    end

    beta2 = par.beta0*exp(-(u.^2)/(2*par.phi^2));
    gamma2 = par.gamma0*exp(-(u.^2)/(2*par.psi^2));

    dS = par.Lambda - par.beta1*S*I/N - beta2*S*T/N - par.mu*S + par.rho*R;

    dE = par.beta1*S*I/N + beta2*S*T/N - (par.mu+par.eta+par.k1)*E;

    dI = par.eta*E - (par.mu+par.gamma1+par.k2+par.nu1)*I;

    dT = par.k1*E + par.k2*I - (par.mu+gamma2+par.nu2)*T;

    dR = par.gamma1*I + gamma2*T - (par.mu+par.rho)*R;

    beta2prime  = -(u/par.phi^2)*beta2;
    gamma2prime = -(u/par.psi^2)*gamma2;

    denomE = par.mu+par.eta+par.k1;
    denomI = par.mu+par.gamma1+par.k2+par.nu1;

    c1 = par.eta/denomE;
    c2 = par.k2/denomI;
    c3 = par.k1/denomE;
    c4 = par.beta1/denomI;

    du = par.sigma^2*( ...
        (c1*c2)*beta2prime*(S/N) ...
        + c3*beta2prime*(S/N) ...
        + (c1*c4)*gamma2prime*(S/N) ...
        - gamma2prime);

    dx = [dS;dE;dI;dT;dR;du];
end
