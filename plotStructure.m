function plotStructure(ax, nodes, elements, meshElements, results, scaleFactor, g, neglectSelfWeight, rigidJoints)
    % plotStructure: Visualizes the FEA model in MATLAB UIAxes
    
    cla(ax);
    hold(ax, 'on');
    axis(ax, 'equal');
    grid(ax, 'on');
    
    if nargin < 6, scaleFactor = 100; end
    if nargin < 7, g = 9.81; end
    if nargin < 8, neglectSelfWeight = false; end
    if nargin < 9, rigidJoints = false; end
    
    % 1. Draw Original Structure (Light Gray)
    for i = 1:height(elements)
        idx1 = find(nodes.ID == elements.Node_1(i));
        idx2 = find(nodes.ID == elements.Node_2(i));
        if isempty(idx1) || isempty(idx2), continue; end
        
        n1 = nodes(idx1, :);
        n2 = nodes(idx2, :);
        line(ax, [n1.X_Coord, n2.X_Coord], [n1.Y_Coord, n2.Y_Coord], 'Color', [0.8 0.8 0.8], 'LineStyle', '--');
    end
    
    % 2. Draw Applied Forces (Green Arrows)
    maxForce = max([abs(nodes.Force_X); abs(nodes.Force_Y); 1e-9]);
    arrowBaseLen = 50; % pixels approx
    for i = 1:height(nodes)
        fx = nodes.Force_X(i);
        fy = nodes.Force_Y(i);
        if abs(fx) > 1e-3 || abs(fy) > 1e-3
            quiver(ax, nodes.X_Coord(i), nodes.Y_Coord(i), fx/maxForce*arrowBaseLen, fy/maxForce*arrowBaseLen, 0, ...
                'Color', [0 0.6 0], 'LineWidth', 2, 'MaxHeadSize', 0.5);
            text(ax, nodes.X_Coord(i) + fx/maxForce*arrowBaseLen, nodes.Y_Coord(i) + fy/maxForce*arrowBaseLen, ...
                sprintf(' %.1f N', sqrt(fx^2+fy^2)), 'Color', [0 0.4 0], 'FontSize', 7);
        end
    end

    % 3. Draw Results (if available)
    if nargin >= 5 && ~isempty(results) && isfield(results, 'displacements')
        % Deformed Nodes
        u = results.displacements;
        if rigidJoints
            x_def = nodes.X_Coord + u(1:3:end) * scaleFactor;
            y_def = nodes.Y_Coord + u(2:3:end) * scaleFactor;
        else
            x_def = nodes.X_Coord + u(1:2:end) * scaleFactor;
            y_def = nodes.Y_Coord + u(2:2:end) * scaleFactor;
        end
        
        % Draw Deformed Truss with Heatmap
        maxStress = max([abs(results.memberStresses); 1e-9]);
        if isnan(maxStress) || isinf(maxStress), maxStress = 1e-9; end
        
        % Colormap for heatmap (Blue-Gray-Red)
        % Blue [0 0 1] -> Gray [0.8 0.8 0.8] -> Red [1 0 0]
        c1 = [linspace(0,0.8,32)', linspace(0,0.8,32)', linspace(1,0.8,32)']; 
        c2 = [linspace(0.8,1,32)', linspace(0.8,0,32)', linspace(0.8,0,32)'];
        cmap = [c1; c2];
        
        for i = 1:height(elements)
            idx1 = find(nodes.ID == elements.Node_1(i));
            idx2 = find(nodes.ID == elements.Node_2(i));
            if isempty(idx1) || isempty(idx2), continue; end
            
            stress = results.memberStresses(i);
            if isnan(stress) || isinf(stress), stress = 0; end
            
            % Map stress to [1, 64] for colormap
            % ratio: -1 (max compression) to 1 (max tension)
            ratio = stress / maxStress; 
            colorIdx = round((ratio + 1) * 31.5) + 1;
            colorIdx = max(1, min(64, colorIdx));
            color = cmap(colorIdx, :);
            
            line(ax, [x_def(idx1), x_def(idx2)], [y_def(idx1), y_def(idx2)], ...
                'Color', color, 'LineWidth', 3);
        end
        
        % Draw Deformed Mesh (Only if not rigidJoints)
        if ~isempty(meshElements) && ~rigidJoints
            allVM = [];
            for i = 1:length(results.meshStresses)
                if ~isempty(results.meshStresses{i})
                    allVM = [allVM; results.meshStresses{i}(:, 4)];
                end
            end
            maxVM = max(allVM) + 1e-9;
            
            for i = 1:height(meshElements)
                el = meshElements(i, :);
                if iscell(el.Node_List), nodeIds = str2num(el.Node_List{1});
                elseif ischar(el.Node_List), nodeIds = str2num(el.Node_List);
                else, nodeIds = el.Node_List; end
                
                for j = 2:(length(nodeIds)-1)
                    triNodeIds = [nodeIds(1), nodeIds(j), nodeIds(j+1)];
                    triIdxs = arrayfun(@(id) find(nodes.ID == id), triNodeIds);
                    
                    % Check if stress data exists for this element
                    if isempty(results.meshStresses{i}) || size(results.meshStresses{i}, 1) < (j-1)
                        continue;
                    end
                    
                    vm = results.meshStresses{i}(j-1, 4);
                    ratio = vm / maxVM;
                    % Heatmap: Yellow -> Orange -> Red (more vibrant)
                    color = [1, 1-ratio, 0]; 
                    if ratio > 0.5, color = [1, (1-ratio)*2, 0]; end
                    if ratio > 0.8, color = [1, 0, 0]; end
                    
                    fill(ax, x_def(triIdxs), y_def(triIdxs), color, ...
                        'FaceAlpha', 0.8, 'EdgeColor', [0.2 0.2 0.2]);
                end
            end
        end
        
        % Plot Deformed Nodes and Numbers
        scatter(ax, x_def, y_def, 30, 'filled', 'MarkerFaceColor', [0.2 0.2 0.2]);
        for i = 1:height(nodes)
            text(ax, x_def(i), y_def(i), [' ' num2str(nodes.ID(i))], 'FontSize', 10, 'FontWeight', 'bold');
        end
        
        % Plot Center of Mass / Gravity
        if isfield(results, 'centerOfMass') && results.totalMass > 0
            com = results.centerOfMass;
            label = 'CoM';
            if g > 0 && ~neglectSelfWeight, label = 'CoG'; end
            plot(ax, com(1), com(2), 'kx', 'MarkerSize', 10, 'LineWidth', 2);
            plot(ax, com(1), com(2), 'ko', 'MarkerSize', 10, 'LineWidth', 1);
            text(ax, com(1), com(2), ['  ' label], 'FontSize', 9, 'FontWeight', 'bold', 'Color', 'k');
        end
        
        % Add colorbar legend (approximate)
        text(ax, 0.02, 0.95, sprintf('Max Stress: %.2f MPa', maxStress), 'Units', 'normalized', 'FontSize', 9, 'FontWeight', 'bold');
        text(ax, 0.02, 0.90, 'Blue: Comp (-) | Red: Tens (+)', 'Units', 'normalized', 'FontSize', 8);
    else
        % Plot Original Nodes and Numbers
        scatter(ax, nodes.X_Coord, nodes.Y_Coord, 30, 'filled', 'MarkerFaceColor', [0.5 0.5 0.5]);
        for i = 1:height(nodes)
            text(ax, nodes.X_Coord(i), nodes.Y_Coord(i), [' ' num2str(nodes.ID(i))], 'FontSize', 10);
        end
    end
    
    % 4. Draw Supports and Reactions
    for i = 1:height(nodes)
        if nodes.Fixed_X(i) || nodes.Fixed_Y(i) || (rigidJoints && nodes.Fixed_Rz(i))
            scatter(ax, nodes.X_Coord(i), nodes.Y_Coord(i), 60, '^', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
            
            if nargin >= 5 && ~isempty(results) && isfield(results, 'reactions')
                if rigidJoints
                    rx = results.reactions((i-1)*3+1);
                    ry = results.reactions((i-1)*3+2);
                else
                    rx = results.reactions(i*2-1);
                    ry = results.reactions(i*2);
                end
                maxR = max(abs(results.reactions)) + 1e-9;
                arrowLen = 40;
                if abs(rx) > 1e-3
                    quiver(ax, nodes.X_Coord(i), nodes.Y_Coord(i), rx/maxR*arrowLen, 0, 0, 'Color', [0.5 0 0.5], 'LineWidth', 2, 'MaxHeadSize', 0.5);
                end
                if abs(ry) > 1e-3
                    quiver(ax, nodes.X_Coord(i), nodes.Y_Coord(i), 0, ry/maxR*arrowLen, 0, 'Color', [0.5 0 0.5], 'LineWidth', 2, 'MaxHeadSize', 0.5);
                end
            end
        end
    end
    
    hold(ax, 'off');
end
