% File: run_global_sensitivity_sampling.m
% Crude global sensitivity: random parameter scaling
% Outcome 1: Pr(successful reprogramming) (binary fate)
% Outcome 2: Mean pluripotency score = (O+S+N) - (G+Cdx)

clear; clc;

p_base = set_yamanaka_params();

tspan = [0 100];
opts  = odeset('RelTol',1e-6,'AbsTol',1e-8);

% Initial fibroblast-like state
X0 = [0.1; 0.1; 0.1; 0.1; 0.1; 1.0; 1.0];

% Parameters to probe
param_names = {'a_O','a_S','a_N','a_G','a_Cdx'};
n_params    = numel(param_names);

n_samples = 50;         % random draws per parameter
scale_min = 0.5;        % 0.5x to 2x
scale_max = 2.0;

% Storage
success_rate   = zeros(n_params,1);   % Pr(fate == 1)
mean_pluri_scr = zeros(n_params,1);   % mean (O+S+N - (G+Cdx))
mean_NANOG     = zeros(n_params,1);   % optional: mean NANOG

for k = 1:n_params

    pname = param_names{k};

    successes   = 0;
    scores      = zeros(n_samples,1);
    nanog_vals  = zeros(n_samples,1);

    for s = 1:n_samples

        p = p_base;

        % Random scaling of one parameter
        scale_factor = scale_min + (scale_max - scale_min)*rand();
        p.(pname) = p.(pname) * scale_factor;

        % Simulate
        [t, X] = ode15s(@(t,X) yamanaka_ode(t, X, p), tspan, X0, opts);
        Xf = X(end,:).';   % final state

        O   = Xf(1);
        S   = Xf(2);
        N   = Xf(5);
        G   = Xf(6);
        Cdx = Xf(7);

        % Binary fate using your classifier
        fate = classify_fate(Xf, 0.7, 0.3);
        if fate == 1
            successes = successes + 1;
        end

        % Continuous pluripotency score
        scores(s) = (O + S + N) - (G + Cdx);

        % NANOG alone (optional)
        nanog_vals(s) = N;
    end

    success_rate(k)   = successes / n_samples;
    mean_pluri_scr(k) = mean(scores);
    mean_NANOG(k)     = mean(nanog_vals);
end

%% Plot 1: binary success probability (may be all zeros)

figure;
bar(success_rate, 'FaceColor', [0.3 0.6 0.8]);
set(gca,'XTick',1:n_params,'XTickLabel',param_names);
ylabel('Pr(successful reprogramming) (fate == pluri)');
xlabel('Parameter scaled (0.5x – 2x)');
title('Global Sensitivity: Binary Success Probability');
grid on;

%% Plot 2: mean pluripotency score

figure;
bar(mean_pluri_scr, 'FaceColor', [0.4 0.8 0.4]);
set(gca,'XTick',1:n_params,'XTickLabel',param_names);
ylabel('Mean pluripotency score: (O+S+N) - (G+CDX2)');
xlabel('Parameter scaled (0.5x – 2x)');
title('Global Sensitivity: Effect on Pluripotency Score');
grid on;

% (Optional) Plot 3: mean NANOG
% figure;
% bar(mean_NANOG, 'FaceColor', [0.8 0.6 0.4]);
% set(gca,'XTick',1:n_params,'XTickLabel',param_names);
% ylabel('Mean final NANOG');
% xlabel('Parameter scaled (0.5x – 2x)');
% title('Global Sensitivity: Effect on NANOG');
% grid on;
