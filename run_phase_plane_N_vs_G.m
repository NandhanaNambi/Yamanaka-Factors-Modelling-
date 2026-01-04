% File: run_phase_plane_N_vs_G.m
% Visualize trajectories in NANOG vs GATA6 plane from multiple ICs

clear; clc;

p = set_yamanaka_params();

tspan = [0 80];
opts  = odeset('RelTol',1e-6,'AbsTol',1e-8);

% Grid of initial N, G
N0_vals = linspace(0, 1.0, 6);
G0_vals = linspace(0, 1.5, 6);

figure; hold on;

for i = 1:length(N0_vals)
    for j = 1:length(G0_vals)

        N0 = N0_vals(i);
        G0 = G0_vals(j);

        % Other genes fixed fibroblast-ish
        O0 = 0.1; S0 = 0.1; K0 = 0.1; M0 = 0.1; Cdx0 = 1.0;

        X0 = [O0; S0; K0; M0; N0; G0; Cdx0];

        [t, X] = ode15s(@(t,X) yamanaka_ode(t, X, p), tspan, X0, opts);

        N_traj = X(:,5);
        G_traj = X(:,6);
        X_final = X(end,:).';
        fate = classify_fate(X_final, 0.7, 0.3);

        % Color by fate
        if fate == 1
            col = [0.2 0.8 0.2];   % pluripotent (green)
        elseif fate == 0
            col = [0.2 0.2 0.8];   % fibroblast (blue)
        else
            col = [0.8 0.6 0.2];   % mixed (orange)
        end

        plot(N_traj, G_traj,'-','Color',col,'LineWidth',1.0);
        plot(N_traj(end), G_traj(end),'o','Color',col,'MarkerFaceColor',col,'MarkerSize',4);
    end
end

xlabel('NANOG');
ylabel('GATA6');
title('Phase-plane Trajectories in NANOG–GATA6 Space');
grid on;

% Add notional regions
xline(0.7,'--','Color',[0.5 0.5 0.5]);
yline(0.3,'--','Color',[0.5 0.5 0.5]);
text(0.8,0.1,'Pluri-like','Color',[0 0.5 0],'FontSize',10);
text(0.1,1.2,'Fibro-like','Color',[0 0 0.5],'FontSize',10);

hold off;
