% =========================================================================
% SIMULATE EXPOSURE PHASE TRANSITIONAL PROBABILITIES
% =========================================================================
% Since exposure phase data is unavailable, we reconstruct the bigram counts
% the animal would have accumulated from 160 exposure trials (8 familiar
% sequences x 20 presentations each), then carry these forward into the
% test phase TP analysis.
%
% Element encoding:  1=A  2=C  3=D  4=F  5=G
% =========================================================================

clear; clc;

% -------------------------------------------------------------------------
% 1. ELEMENT DEFINITIONS
% -------------------------------------------------------------------------
elementNames = {'A','C','D','F','G'};
nElements    = numel(elementNames);

% -------------------------------------------------------------------------
% 2. FAMILIAR SEQUENCES (from task design)
%    Each row is one familiar sequence, zero-padded to length 6
%    Encoding: A=1, C=2, D=3, F=4, G=5
% -------------------------------------------------------------------------
%                      Fam  El1  El2  El3  El4  El5  El6
familiarSequences = [ ...
    2,  1, 2, 4, 2, 0, 0;   % A C F C
    3,  1, 2, 4, 2, 5, 0;   % A C F C G
    4,  1, 2, 5, 4, 0, 0;   % A C G F
    6,  1, 2, 5, 4, 2, 5;   % A C G F C G
    7,  1, 3, 2, 4, 0, 0;   % A D C F
    8,  1, 3, 2, 4, 2, 0;   % A D C F C
    9,  1, 3, 2, 4, 2, 5;   % A D C F C G
    11, 1, 3, 2, 5, 4, 2;   % A D C G F C
];

nFamiliar       = size(familiarSequences, 1);
nExposureTrials = 160;
nRepsEach       = nExposureTrials / nFamiliar;   % = 20

fprintf('Simulating exposure phase:\n');
fprintf('  %d familiar sequences x %d repetitions = %d trials\n\n', ...
    nFamiliar, nRepsEach, nExposureTrials);

% -------------------------------------------------------------------------
% 3. ACCUMULATE BIGRAM COUNTS FROM SIMULATED EXPOSURE
% -------------------------------------------------------------------------
bigram_counts_exposure = zeros(nElements, nElements);

for s = 1:nFamiliar
    seq  = familiarSequences(s, 2:end);   % strip the familiar-ID column
    seq  = seq(seq > 0);                  % strip zero padding

    % Extract bigrams from this sequence
    for pos = 1:numel(seq)-1
        i = seq(pos);
        j = seq(pos+1);
        bigram_counts_exposure(i,j) = bigram_counts_exposure(i,j) + nRepsEach;
    end
end

% Compute TP matrix from exposure counts
row_totals_exposure = sum(bigram_counts_exposure, 2);
TP_exposure = bigram_counts_exposure ./ max(row_totals_exposure, 1);

% -------------------------------------------------------------------------
% 4. REPORT SIMULATED EXPOSURE STATISTICS
% -------------------------------------------------------------------------
fprintf('--- Bigram counts after simulated exposure (per bigram) ---\n');
fprintf('%-6s %-6s %10s %10s\n', 'Pred','Succ','Count','TP');
fprintf('%s\n', repmat('-',1,36));

for i = 1:nElements
    for j = 1:nElements
        if bigram_counts_exposure(i,j) > 0
            fprintf('%-6s %-6s %10.0f %10.3f\n', ...
                elementNames{i}, elementNames{j}, ...
                bigram_counts_exposure(i,j), ...
                TP_exposure(i,j));
        end
    end
end

% Also report how many times each element appeared as a predecessor
fprintf('\n--- Predecessor marginal counts ---\n');
for i = 1:nElements
    if row_totals_exposure(i) > 0
        fprintf('  %s appeared as predecessor %d times\n', ...
            elementNames{i}, row_totals_exposure(i));
    end
end

% -------------------------------------------------------------------------
% 5. VISUALISE THE EXPOSURE-PHASE TP MATRIX
% -------------------------------------------------------------------------
figure('Name','Simulated Exposure Phase TP Matrix', ...
       'Position',[100 100 480 400], 'Color','w');

imagesc(TP_exposure, [0 1]);
colormap('hot');
cb = colorbar;
cb.Label.String = 'Transitional probability';
cb.Label.FontSize = 11;
axis square;

set(gca, 'XTick',1:nElements, 'XTickLabel', elementNames, ...
         'YTick',1:nElements, 'YTickLabel', elementNames, ...
         'FontSize', 12);
xlabel('Successor element', 'FontSize', 13);
ylabel('Predecessor element', 'FontSize', 13);
title({'Simulated exposure phase', 'Transitional probability matrix'}, ...
      'FontSize', 13, 'FontWeight', 'normal');

% Annotate each cell with its TP value
for i = 1:nElements
    for j = 1:nElements
        tp_val = TP_exposure(i,j);
        if tp_val > 0
            % Choose text colour for contrast against hot colormap
            textCol = [1 1 1];        % white on dark cells
            if tp_val > 0.7
                textCol = [0 0 0];    % black on bright cells
            end
            text(j, i, sprintf('%.2f', tp_val), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontSize', 11, 'FontWeight', 'bold', ...
                'Color', textCol);
        end
    end
end

% -------------------------------------------------------------------------
% 6. VISUALISE AS A TRANSITION GRAPH
%    Node = element, directed edge = bigram, weight = TP
% -------------------------------------------------------------------------
figure('Name','Simulated Exposure Phase — Transition Graph', ...
       'Position',[600 100 560 500], 'Color','w');
hold on; axis off; axis equal;

% Node positions arranged in a rough circle
theta     = linspace(pi/2, pi/2 + 2*pi*(1 - 1/nElements), nElements);
nodeX     = cos(theta);
nodeY     = sin(theta);
nodeR     = 0.12;   % node radius (normalised)
arrowLen  = 0.04;

colours_node = [0.20 0.47 0.75;   % A
                0.85 0.37 0.01;   % C
                0.47 0.67 0.19;   % D
                0.49 0.18 0.56;   % F
                0.64 0.08 0.18];  % G

maxCount = max(bigram_counts_exposure(:));

for i = 1:nElements
    for j = 1:nElements
        if bigram_counts_exposure(i,j) == 0; continue; end

        tp_val  = TP_exposure(i,j);
        lw      = 0.5 + 4 * tp_val;          % line width scales with TP
        alpha   = 0.3 + 0.7 * tp_val;        % opacity scales with TP

        % Direction vector between nodes
        dx = nodeX(j) - nodeX(i);
        dy = nodeY(j) - nodeY(i);
        d  = sqrt(dx^2 + dy^2);
        ux = dx/d; uy = dy/d;

        % Start and end points offset to node edge
        x1 = nodeX(i) + ux * nodeR;
        y1 = nodeY(i) + uy * nodeR;
        x2 = nodeX(j) - ux * nodeR;
        y2 = nodeY(j) - uy * nodeR;

        % Small lateral offset so bidirectional edges don't overlap
        ox = -uy * 0.03; oy =  ux * 0.03;

        % Draw edge
        plot([x1+ox, x2+ox], [y1+oy, y2+oy], '-', ...
             'Color', [colours_node(i,:), alpha], 'LineWidth', lw);

        % Arrowhead
        ax = x2+ox - ux*arrowLen + uy*0.02;
        ay = y2+oy - uy*arrowLen - ux*0.02;
        bx = x2+ox - ux*arrowLen - uy*0.02;
        by = y2+oy - uy*arrowLen + ux*0.02;
        fill([x2+ox, ax, bx], [y2+oy, ay, by], ...
             colours_node(i,:), 'EdgeColor','none', ...
             'FaceAlpha', alpha);

        % TP label at edge midpoint
        mx = (x1+x2)/2 + ox*2;
        my = (y1+y2)/2 + oy*2;
        text(mx, my, sprintf('%.2f', tp_val), ...
             'FontSize', 8, 'Color', colours_node(i,:)*0.7, ...
             'HorizontalAlignment','center');
    end
end

% Draw nodes on top
for i = 1:nElements
    rectangle('Position',[nodeX(i)-nodeR, nodeY(i)-nodeR, 2*nodeR, 2*nodeR], ...
              'Curvature',[1 1], ...
              'FaceColor', colours_node(i,:), ...
              'EdgeColor', 'w', 'LineWidth', 2);
    text(nodeX(i), nodeY(i), elementNames{i}, ...
         'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
         'FontSize', 16, 'FontWeight', 'bold', 'Color', 'w');
end

title({'Simulated exposure phase', 'Transition graph (edge width \propto TP)'}, ...
      'FontSize', 13, 'FontWeight', 'normal');
hold off;

% -------------------------------------------------------------------------
% 7. SAVE SIMULATED EXPOSURE BASELINE FOR USE IN TP ANALYSIS
% -------------------------------------------------------------------------
save('exposure_baseline.mat', ...
     'bigram_counts_exposure', 'TP_exposure', ...
     'row_totals_exposure',    'elementNames', ...
     'familiarSequences',      'nRepsEach');

fprintf('\nBaseline saved to exposure_baseline.mat\n');
fprintf('Load this into transitional_probabilities.m to seed the test-phase analysis.\n');
