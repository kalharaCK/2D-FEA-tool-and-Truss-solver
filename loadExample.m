function [nodes, elements, meshElements] = loadExample(type)
    % loadExample: Returns example data for FEA
    % type: 'mesh' (default) or 'truss'
    
    if nargin < 1, type = 'mesh'; end
    
    if strcmpi(type, 'mesh')
        % --- Plate with Hole (Mesh) ---
        id = (1:8)';
        x = [0; 200; 200; 0; 50; 150; 150; 50];
        y = [0; 0; 200; 200; 50; 50; 150; 150];
        fx = zeros(8, 1); fy = zeros(8, 1); mz = zeros(8, 1);
        fy(3) = -500; fy(4) = -500;
        ux_fixed = [true; false; false; true; false; false; false; false]';
        uy_fixed = [true; true; false; false; false; false; false; false]';
        rz_fixed = [false; false; false; false; false; false; false; false]';
        
        nodes = table(id, x, y, fx, fy, mz, ux_fixed', uy_fixed', rz_fixed', ...
            'VariableNames', {'ID', 'X_Coord', 'Y_Coord', 'Force_X', 'Force_Y', 'Moment_Mz', 'Fixed_X', 'Fixed_Y', 'Fixed_Rz'});
        
        elements = table([], [], [], [], [], [], [], 'VariableNames', {'ID', 'Node_1', 'Node_2', 'Youngs_Modulus', 'Area', 'Inertia_I', 'Density'});
        
        mesh_id = [1; 2; 3; 4];
        mesh_nodes = {'1,2,6,5'; '2,3,7,6'; '3,4,8,7'; '4,1,5,8'};
        meshElements = table(mesh_id, mesh_nodes, repmat(200000,4,1), repmat(0.3,4,1), repmat(1,4,1), repmat(7850,4,1), ...
            'VariableNames', {'ID', 'Node_List', 'Youngs_Modulus', 'Poissons_Ratio', 'Thickness', 'Density'});
            
    else
        % --- Simple Bridge (Truss/Frame) ---
        id = (1:6)';
        x = [0; 100; 200; 300; 100; 200];
        y = [0; 0; 0; 0; 80; 80];
        fx = zeros(6, 1); fy = zeros(6, 1); mz = zeros(6, 1);
        fy(5) = -1000; fy(6) = -1000; % Loads on top nodes
        ux_fixed = [true; false; false; false; false; false]';
        uy_fixed = [true; false; false; true; false; false]';
        rz_fixed = [false; false; false; false; false; false]';
        
        nodes = table(id, x, y, fx, fy, mz, ux_fixed', uy_fixed', rz_fixed', ...
            'VariableNames', {'ID', 'X_Coord', 'Y_Coord', 'Force_X', 'Force_Y', 'Moment_Mz', 'Fixed_X', 'Fixed_Y', 'Fixed_Rz'});
            
        % Truss/Frame Elements
        e_id = (1:9)';
        n1 = [1; 2; 3; 1; 2; 3; 4; 5; 2];
        n2 = [2; 3; 4; 5; 5; 6; 6; 6; 6];
        elements = table(e_id, n1, n2, repmat(210000,9,1), repmat(200,9,1), repmat(1666.7,9,1), repmat(7850,9,1), ...
            'VariableNames', {'ID', 'Node_1', 'Node_2', 'Youngs_Modulus', 'Area', 'Inertia_I', 'Density'});
            
        meshElements = table([], [], [], [], [], [], 'VariableNames', {'ID', 'Node_List', 'Youngs_Modulus', 'Poissons_Ratio', 'Thickness', 'Density'});
    end
end
