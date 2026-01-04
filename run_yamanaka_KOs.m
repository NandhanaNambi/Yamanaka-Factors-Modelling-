% File: run_yamanaka_KOs.m
% Regenerates the knockout figure:
% Baseline vs SOX2 KO vs NANOG KO vs MYC KO
% Plots OCT4, NANOG, GATA6, CDX2 in a 2x2 subplot.

clear; clc;

%% 1) Load base parameters and setup simulation
p_base = set_yamanaka_params();   % your parameter function

% Fibroblast-like initial condition
% [O  S  K  M  N  G  Cdx]
X0 = [0.1; 0.1; 0.1; 0.1; 0.1; 1.0; 1.0];

tspan = [0 100];
opts  = odeset('RelTol',1e-6,'AbsTol',1e-8);

%% 2) Baseline simulation
[t_base, X_base] = ode15s(@(t,X) yamanaka_ode(t, X, p_base), tspan, X0, opts);

%% 3) SOX2 knockout (a_S = 0)
p_Sox2KO       = p_base;
p_Sox2KO.a_S   = 0;        % no SOX2 production

[t_Sox2, X_Sox2] = ode15s(@(t,X) yamanaka_ode(t, X, p_Sox2KO), tspan, X0, opts);

%% 4) NANOG knockout (a_N = 0)
p_NanogKO       = p_base;
p_NanogKO.a_N   = 0;       % no NANOG production

[t_Nanog, X_Nanog] = ode15s(@(t,X) yamanaka_ode(t, X, p_NanogKO), tspan, X0, opts);

%% 5) MYC knockout (remove external OSKM drive)
p_MycKO         = p_base;
p_MycKO.M_ext   = 0;       % remove MYC overexpression input

[t_Myc, X_Myc] = ode15s(@(t,X) yamanaka_ode(t, X, p_MycKO), tspan, X0, opts);

%% 6) Plot OCT4, NANOG, GATA6, CDX2 for all conditions

genes_idx   = [1 5 6 7];   % columns: OCT4, NANOG, GATA6, CDX2
gene_names  = {'OCT4','NANOG','GATA6','CDX2'};

figure;
for k = 1:length(genes_idx)
    idx = genes_idx(k);

    subplot(2,2,k);
    hold on;

    plot(t_base,   X_base(:,idx),  'LineWidth',1.5);           % baseline
    plot(t_Sox2,   X_Sox2(:,idx),  '--',  'LineWidth',1.2);    % SOX2 KO
    plot(t_Nanog,  X_Nanog(:,idx), ':',   'LineWidth',1.5);    % NANOG KO
    plot(t_Myc,    X_Myc(:,idx),   '-.',  'LineWidth',1.2);    % MYC KO

    xlabel('Time');
    ylabel('Expression (a.u.)');
    title(gene_names{k});
    grid on;
    if k == 1
        legend({'Baseline','SOX2 KO','NANOG KO','MYC KO'}, ...
               'Location','best');
    end
end

sgtitle('Effect of SOX2, NANOG, and MYC Knockouts on Fate Dynamics');
