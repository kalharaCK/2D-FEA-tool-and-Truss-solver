% TrussSolver 2D: MATLAB Example Script
% This script demonstrates how to use the solveFEA function.

% 1. Define Nodes
% Columns: id, x, y, fx, fy, ux_fixed, uy_fixed
nodes = table([1; 2; 3; 4], [0; 100; 100; 0], [0; 0; 100; 100], ...
    [0; 0; 500; 0], [0; 0; 0; 0], [true; false; false; true], [true; true; false; false], ...
    'VariableNames', {'id', 'x', 'y', 'fx', 'fy', 'ux_fixed', 'uy_fixed'});

% 2. Define Truss Elements
% Columns: id, node1, node2, E, A, rho
elements = table([1; 2], [1; 2], [2; 3], [200000; 200000], [100; 100], [7850; 7850], ...
    'VariableNames', {'id', 'node1', 'node2', 'E', 'A', 'rho'});

% 3. Define Mesh Elements (Optional)
meshElements = struct('id', 1, 'nodes', [1, 2, 3, 4], 'E', 200000, 'v', 0.3, 't', 1, 'rho', 7850);

% 4. Run Solver
results = solveFEA(nodes, elements, meshElements);

% 5. Display Results
fprintf('Displacements (mm):\n');
disp(results.displacements);

fprintf('Member Forces (N):\n');
disp(results.memberForces);

% 6. Simple Plot
figure; hold on; grid on; axis equal;
title('TrussSolver 2D: Original vs Deformed (Scale: 100x)');
xlabel('X (mm)'); ylabel('Y (mm)');

scale = 100;
for i = 1:height(elements)
    el = elements(i, :);
    n1 = nodes(nodes.id == el.node1, :);
    n2 = nodes(nodes.id == el.node2, :);
    
    % Original
    plot([n1.x, n2.x], [n1.y, n2.y], 'k--', 'LineWidth', 1);
    
    % Deformed
    u1 = results.displacements((nodes.id == el.node1)*2-1 : (nodes.id == el.node1)*2);
    u2 = results.displacements((nodes.id == el.node2)*2-1 : (nodes.id == el.node2)*2);
    
    plot([n1.x + u1(1)*scale, n2.x + u2(1)*scale], ...
         [n1.y + u1(2)*scale, n2.y + u2(2)*scale], 'r-', 'LineWidth', 2);
end
legend('Original', 'Deformed');
