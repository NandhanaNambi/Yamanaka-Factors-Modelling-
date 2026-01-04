% File: run_C_modulation.m
% Effect of a slow cell-cycle / chromatin variable C(t)

clear; clc;

% Load all model parameters
p_base = set_yamanaka_params();

% --------- 1) No C modulation case -----------------
p_nC = p_base;
p_nC.useC  = false;      % disable C
p_nC.C_fun = @(t) 0;     % unused

% --------- 2) With C modulation ---------------------
p_C = p_base;
p_C.useC = true;

% Define a slow oscillatory C(t), e.g. mimicking cycling phases
p_C.C_fun = @(t) 0.5 + 0.4*sin(2*pi*t/60);   % period ~60 time units

% Make C actually affect some genes (pluripotency)
p_C.gamma_O = 0.5;
p_C.gamma_S = 0.5;
p_C.gamma_N = 0.5;
% leave others at 0 for now

% --------- 3) Initial conditions (fibroblast-like) -----
X0 = [0.1; 0.1; 0.1; 0.1; 0.1; 1.0; 1.0];   % [O S K M N G Cdx]

tspan = [0 120];
opts  = odeset('RelTol',1e-6,'AbsTol',1e-8);

% --------- 4) Simulate both cases ----------------------
[t1, X1] = ode15s(@(t,X) yamanaka_ode(t, X, p_nC), tspan, X0, opts);
[t2, X2] = ode15s(@(t,X) yamanaka_ode(t, X, p_C),  tspan, X0, opts);

O1 = X1(:,1);  N1 = X1(:,5);  G1 = X1(:,6);  Cdx1 = X1(:,7);
O2 = X2(:,1);  N2 = X2(:,5);  G2 = X2(:,6);  Cdx2 = X2(:,7);

% For plotting C(t) itself
C_vals = arrayfun(p_C.C_fun, t2);

% --------- 5) Plots -----------------------------------

figure;

subplot(2,3,1);
plot(t1,O1,'LineWidth',1.5); hold on;
plot(t2,O2,'--','LineWidth',1.5);
xlabel('Time'); ylabel('OCT4');
legend({'No C','With C(t)'},'Location','best'); grid on;

subplot(2,3,2);
plot(t1,N1,'LineWidth',1.5); hold on;
plot(t2,N2,'--','LineWidth',1.5);
xlabel('Time'); ylabel('NANOG');
grid on;

subplot(2,3,3);
plot(t2, C_vals,'LineWidth',1.5);
xlabel('Time'); ylabel('C(t)');
title('Cell-cycle / chromatin activity'); grid on;

subplot(2,3,4);
plot(t1,G1,'LineWidth',1.5); hold on;
plot(t2,G2,'--','LineWidth',1.5);
xlabel('Time'); ylabel('GATA6'); grid on;

subplot(2,3,5);
plot(t1,Cdx1,'LineWidth',1.5); hold on;
plot(t2,Cdx2,'--','LineWidth',1.5);
xlabel('Time'); ylabel('CDX2'); grid on;

sgtitle('Effect of Slow Cell-Cycle / Chromatin Variable on Fate Dynamics');
