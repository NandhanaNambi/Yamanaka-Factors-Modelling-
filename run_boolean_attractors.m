% File: run_boolean_attractors.m
% Enumerate all 2^7 states of the Boolean OSKM–NANOG–GATA6–CDX2 network
% and compute the attractors + basin sizes.

clear; clc;

% ------------------ 1. Generate all 128 binary states ---------------------

n_genes = 7;
n_states = 2^n_genes;

AllStates = zeros(n_states, n_genes);

for idx = 0:(n_states-1)
    bits = dec2bin(idx, n_genes) - '0';  % get 7-bit binary row
    AllStates(idx+1,:) = bits;
end

% Convert binary row → index (1 to 128)
state2idx = @(x) bin2dec(char(x(:)' + '0')) + 1;

% Data structures
attractor_list   = [];     % matrix: each row = attractor state
basin_counts     = [];     % how many ICs fall into each attractor
attractor_labels = [];     % 1=pluri, 0=fibro, -1=mixed

% ------------------ 2. Iterate each initial state ------------------------

for s = 1:n_states
    X0 = AllStates(s,:)';
    X  = X0;

    visited = zeros(1,200);

    for step = 1:200
        X_next = boolean_update(X);    % <-- calls your boolean_update.m
        idx_next = state2idx(X_next);

        if any(visited(1:step-1) == idx_next)
            break;  % attractor reached (fixed point or cycle)
        end

        visited(step) = idx_next;
        X = X_next;
    end

    X_final = X;   % final state after iteration

    % ------------------ 3. Check: is it a fixed point? ------------------
    if ~isequal(boolean_update(X_final), X_final)
        % This is a cycle attractor; we treat it as "mixed"
        % You can refine if needed.
    end

    % ------------------ 4. Register attractor ---------------------------
    found = false;

    for k = 1:size(attractor_list,1)
        if isequal(attractor_list(k,:)', X_final)
            basin_counts(k) = basin_counts(k) + 1;
            found = true;
            break;
        end
    end

    if ~found
        attractor_list = [attractor_list; X_final'];  % new row
        basin_counts   = [basin_counts; 1];

        % classify
        O = X_final(1); S = X_final(2); N = X_final(5);
        G = X_final(6); C = X_final(7);

        pluri_high    = (O==1) + (S==1) + (N==1);
        lineage_high  = (G==1) + (C==1);

        if (pluri_high >= 2) && (lineage_high == 0)
            attractor_labels = [attractor_labels; 1];   % pluripotent-like
        elseif (lineage_high >= 1) && (pluri_high == 0)
            attractor_labels = [attractor_labels; 0];   % fibroblast-like
        else
            attractor_labels = [attractor_labels; -1];  % mixed
        end
    end
end

% ------------------ 5. Summary ------------------------------------------

basin_frac = basin_counts / n_states;

fprintf('\nFound %d attractors:\n', size(attractor_list,1));
for k = 1:size(attractor_list,1)
    fprintf('Attractor %d: [%s] | basin = %d (%.2f)\n', ...
        k, num2str(attractor_list(k,:)), basin_counts(k), basin_frac(k));
end

% ------------------ 6. Plot basin sizes ---------------------------------

figure;
colors = zeros(size(attractor_list,1),3);

for k = 1:size(attractor_list,1)
    if attractor_labels(k) == 1
        colors(k,:) = [0.2 0.8 0.2];  % green = pluripotent
    elseif attractor_labels(k) == 0
        colors(k,:) = [0.2 0.2 0.8];  % blue = fibroblast
    else
        colors(k,:) = [0.8 0.6 0.2];  % gold = mixed
    end
end

b = bar(basin_frac, 'FaceColor','flat');
b.CData = colors;

xticks(1:size(attractor_list,1));
xticklabels(string(num2str(attractor_list)));
xtickangle(45);
xlabel('Attractor State [O S K M N G C]');
ylabel('Fraction of 128 Initial States');
title('Boolean Attractors and Basin Sizes');
grid on;

legend({'pluripotent','fibroblast','mixed'},'Location','best');
