
% =========================================================================
% LOCAL FUNCTION: draw_transition_graph
%   Draws a directed transition graph into the current axes.
%   tp_mat    — [nEl x nEl] transitional probability matrix
%   elemNames — cell array of element name strings
% =========================================================================
function draw_transition_graph(tp_mat, elemNames)
 
nEl      = numel(elemNames);
hold on; axis off; axis equal;
 
theta = linspace(pi/2, pi/2 + 2*pi*(1 - 1/nEl), nEl);
nodeX = cos(theta);
nodeY = sin(theta);
nodeR    = 0.12;
arrowLen = 0.04;
 
colours_node = [0.20 0.47 0.75;   % A
                0.85 0.37 0.01;   % C
                0.47 0.67 0.19;   % D
                0.49 0.18 0.56;   % F
                0.64 0.08 0.18];  % G
 
for i = 1:nEl
    for j = 1:nEl
        if tp_mat(i,j) == 0; continue; end
 
        tp_val = tp_mat(i,j);
        lw     = 0.5 + 4 * tp_val;
        alpha  = 0.3 + 0.7 * tp_val;
 
        dx = nodeX(j) - nodeX(i);
        dy = nodeY(j) - nodeY(i);
        d  = sqrt(dx^2 + dy^2);
        ux = dx/d; uy = dy/d;
 
        x1 = nodeX(i) + ux * nodeR;
        y1 = nodeY(i) + uy * nodeR;
        x2 = nodeX(j) - ux * nodeR;
        y2 = nodeY(j) - uy * nodeR;
 
        ox = -uy * 0.03; oy = ux * 0.03;
 
        plot([x1+ox, x2+ox], [y1+oy, y2+oy], '-', ...
             'Color', [colours_node(i,:), alpha], 'LineWidth', lw);
 
        ax = x2+ox - ux*arrowLen + uy*0.02;
        ay = y2+oy - uy*arrowLen - ux*0.02;
        bx = x2+ox - ux*arrowLen - uy*0.02;
        by = y2+oy - uy*arrowLen + ux*0.02;
        fill([x2+ox, ax, bx], [y2+oy, ay, by], ...
             colours_node(i,:), 'EdgeColor','none', 'FaceAlpha', alpha);
 
        mx = (x1+x2)/2 + ox*2;
        my = (y1+y2)/2 + oy*2;
        text(mx, my, sprintf('%.2f', tp_val), ...
             'FontSize', 7, 'Color', colours_node(i,:)*0.7, ...
             'HorizontalAlignment','center');
    end
end
 
for i = 1:nEl
    rectangle('Position',[nodeX(i)-nodeR, nodeY(i)-nodeR, 2*nodeR, 2*nodeR], ...
              'Curvature',[1 1], ...
              'FaceColor', colours_node(i,:), ...
              'EdgeColor', 'w', 'LineWidth', 2);
    text(nodeX(i), nodeY(i), elemNames{i}, ...
         'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
         'FontSize', 14, 'FontWeight', 'bold', 'Color', 'w');
end
 
hold off;
end