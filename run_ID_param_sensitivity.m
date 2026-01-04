% File: run_1D_param_sensitivity.m
% 1D sensitivity: vary a_O and a_N separately and track final gene levels + fate

clear; clc;

p_base = set_yamanaka_params();

tspan = [0 100];
opts  = odeset('RelTol',1e-6,'AbsTol',1e-8);

% Initial fibroblast-like state
X0 = [0.1; 0.1; 0.1; 0.1; 0.1; 1.0; 1.0];

% --- Sweep a_O ---
aO_vals = linspace(0.2, 2.0, 25);
O_end_aO   = zeros(size(aO_vals));
N_end_aO   = zeros(size(aO_vals));
G_end_aO   = zeros(size(aO_vals));
Cdx_end_aO = zeros(size(aO_vals));
fate_aO    = zeros(size(aO_vals));

for i = 1:length(aO_vals)
    p = p_base;
    p.a_O = aO_vals(i);

    [t, X] = ode15s(@(t,X) yamanaka_ode(t, X, p), tspan, X0, opts);
    Xf = X(end,:).';

    O_end_aO(i)   = Xf(1);
    N_end_aO(i)   = Xf(5);
    G_end_aO(i)   = Xf(6);
    Cdx_end_aO(i) = Xf(7);
    fate_aO(i)    = classify_fate(Xf, 0.7, 0.3);
end

% --- Sweep a_N ---
aN_vals = linspace(0.2, 2.0, 25);
O_end_aN   = zeros(size(aN_vals));
N_end_aN   = zeros(size(aN_vals));
G_end_aN   = zeros(size(aN_vals));
Cdx_end_aN = zeros(size(aN_vals));
fate_aN    = zeros(size(aN_vals));

for i = 1:length(aN_vals)
    p = p_base;
    p.a_N = aN_vals(i);

    [t, X] = ode15s(@(t,X) yamanaka_ode(t, X, p), tspan, X0, opts);
    Xf = X(end,:).';

    O_end_aN(i)   = Xf(1);
    N_end_aN(i)   = Xf(5);
    G_end_aN(i)   = Xf(6);
    Cdx_end_aN(i) = Xf(7);
    fate_aN(i)    = classify_fate(Xf, 0.7, 0.3);
end

% --- Plot results for a_O sweep ---
figure;

subplot(2,2,1);
plot(aO_vals, O_end_aO,'-o','LineWidth',1.2); hold on;
plot(aO_vals, N_end_aO,'-s','LineWidth',1.2);
xlabel('\alpha_{OCT4}');
ylabel('Final Expression');
legend({'OCT4','NANOG'},'Location','best');
title('Final Pluripotency Factors vs \alpha_{OCT4}');
grid on;

subplot(2,2,2);
plot(aO_vals, G_end_aO,'-o','LineWidth',1.2); hold on;
plot(aO_vals, Cdx_end_aO,'-s','LineWidth',1.2);
xlabel('\alpha_{OCT4}');
ylabel('Final Expression');
legend({'GATA6','CDX2'},'Location','best');
title('Final Lineage Factors vs \alpha_{OCT4}');
grid on;

subplot(2,2,3);
plot(aO_vals, fate_aO,'-o','LineWidth',1.2);
xlabel('\alpha_{OCT4}');
ylabel('Fate code');
yticks([-1 0 1]);
yticklabels({'mixed','fibro','pluri'});
title('Fate Classification vs \alpha_{OCT4}');
grid on;

sgtitle('1D Sensitivity: Effect of OCT4 Production Rate');

% --- Plot results for a_N sweep ---
figure;

subplot(2,2,1);
plot(aN_vals, O_end_aN,'-o','LineWidth',1.2); hold on;
plot(aN_vals, N_end_aN,'-s','LineWidth',1.2);
xlabel('\alpha_{NANOG}');
ylabel('Final Expression');
legend({'OCT4','NANOG'},'Location','best');
title('Final Pluripotency Factors vs \alpha_{NANOG}');
grid on;

subplot(2,2,2);
plot(aN_vals, G_end_aN,'-o','LineWidth',1.2); hold on;
plot(aN_vals, Cdx_end_aN,'-s','LineWidth',1.2);
xlabel('\alpha_{NANOG}');
ylabel('Final Expression');
legend({'GATA6','CDX2'},'Location','best');
title('Final Lineage Factors vs \alpha_{NANOG}');
grid on;

subplot(2,2,3);
plot(aN_vals, fate_aN,'-o','LineWidth',1.2);
xlabel('\alpha_{NANOG}');
ylabel('Fate code');
yticks([-1 0 1]);
yticklabels({'mixed','fibro','pluri'});
title('Fate Classification vs \alpha_{NANOG}');
grid on;

sgtitle('1D Sensitivity: Effect of NANOG Production Rate');
