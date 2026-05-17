function results = solveFEA(nodes, elements, meshElements, g, neglectSelfWeight, rigidJoints)
    % solveFEA: MATLAB implementation of the 2D FEA Engine
    
    % 1. Initialize the output variable
    results = struct();
    results.displacements = [];
    results.reactions = [];
    results.memberForces = [];
    results.memberStresses = [];
    results.memberStrains = [];
    results.memberCT = {}; 
    results.memberMoments_1 = []; % For Frame
    results.memberMoments_2 = []; % For Frame
    results.meshStresses = {};
    results.meshStrains = {};
    results.centerOfMass = [0, 0];
    results.totalMass = 0;

    if nargin < 4, g = 9.81; end
    if nargin < 5, neglectSelfWeight = false; end
    if nargin < 6, rigidJoints = false; end
    
    if nargin < 1 || isempty(nodes)
        return;
    end
    
    % Ensure elements and meshElements tables exist even if empty
    if nargin < 2 || isempty(elements)
        elements = table([], [], [], [], [], [], [], 'VariableNames', {'ID', 'Node_1', 'Node_2', 'Youngs_Modulus', 'Area', 'Inertia_I', 'Density'});
    end
    if nargin < 3 || isempty(meshElements)
        meshElements = table([], [], [], [], [], [], 'VariableNames', {'ID', 'Node_List', 'Youngs_Modulus', 'Poissons_Ratio', 'Thickness', 'Density'});
    end
    
    numNodes = height(nodes);
    dofPerNode = 2;
    if rigidJoints, dofPerNode = 3; end
    numDOFs = numNodes * dofPerNode;
    
    results.displacements = zeros(numDOFs, 1);
    results.reactions = zeros(numDOFs, 1);
    
    nodeMap = containers.Map('KeyType', 'double', 'ValueType', 'double');
    for i = 1:numNodes
        nodeMap(nodes.ID(i)) = i;
    end
    
    K_global = zeros(numDOFs, numDOFs);
    F_global = zeros(numDOFs, 1);
    
    totalMass = 0;
    weightedPos = [0, 0];
    
    % 3. Assemble Elements
    numTruss = height(elements);
    for i = 1:numTruss
        el = elements(i, :);
        if ~isKey(nodeMap, el.Node_1) || ~isKey(nodeMap, el.Node_2), continue; end
        idx1 = nodeMap(el.Node_1);
        idx2 = nodeMap(el.Node_2);
        n1 = nodes(idx1, :); n2 = nodes(idx2, :);
        
        L = sqrt((n2.X_Coord - n1.X_Coord)^2 + (n2.Y_Coord - n1.Y_Coord)^2);
        if L < 1e-6, continue; end
        
        c = (n2.X_Coord - n1.X_Coord) / L;
        s = (n2.Y_Coord - n1.Y_Coord) / L;
        E = el.Youngs_Modulus;
        A = el.Area;
        
        if rigidJoints
            % Frame Element (Axial + Bending)
            if ismember('Inertia_I', elements.Properties.VariableNames)
                I = el.Inertia_I;
            else
                I = 0; % Fallback if column is missing
            end
            % Local stiffness matrix (6x6)
            k_axial = (E*A/L) * [1 0 0 -1 0 0; 0 0 0 0 0 0; 0 0 0 0 0 0; -1 0 0 1 0 0; 0 0 0 0 0 0; 0 0 0 0 0 0];
            k_bending = (E*I/L^3) * [0 0 0 0 0 0; 0 12 6*L 0 -12 6*L; 0 6*L 4*L^2 0 -6*L 2*L^2; 0 0 0 0 0 0; 0 -12 -6*L 0 12 -6*L; 0 6*L 2*L^2 0 -6*L 4*L^2];
            k_local_frame = k_axial + k_bending;
            
            % Transformation matrix (6x6)
            T = [c s 0 0 0 0; -s c 0 0 0 0; 0 0 1 0 0 0; 0 0 0 c s 0; 0 0 0 -s c 0; 0 0 0 0 0 1];
            k_local = T' * k_local_frame * T;
            dofs = [(idx1-1)*3+1, (idx1-1)*3+2, (idx1-1)*3+3, (idx2-1)*3+1, (idx2-1)*3+2, (idx2-1)*3+3];
        else
            % Truss Element (Axial only)
            k_val = (E * A) / L;
            k_local = k_val * [c*c, c*s, -c*c, -c*s; c*s, s*s, -c*s, -s*s; -c*c, -c*s, c*c, c*s; -c*s, -s*s, c*s, s*s];
            dofs = [(idx1-1)*2+1, (idx1-1)*2+2, (idx2-1)*2+1, (idx2-1)*2+2];
        end
        
        K_global(dofs, dofs) = K_global(dofs, dofs) + k_local;
        
        % Self-weight
        if ismember('Density', elements.Properties.VariableNames)
            dVal = el.Density;
            if ~isnan(dVal)
                mass = dVal * A * L * 1e-9;
                totalMass = totalMass + mass;
                midPoint = [(n1.X_Coord + n2.X_Coord)/2, (n1.Y_Coord + n2.Y_Coord)/2];
                weightedPos = weightedPos + mass * midPoint;
                if ~neglectSelfWeight
                    weight = mass * g;
                    if rigidJoints
                        F_global((idx1-1)*3+2) = F_global((idx1-1)*3+2) - weight/2;
                        F_global((idx2-1)*3+2) = F_global((idx2-1)*3+2) - weight/2;
                    else
                        F_global((idx1-1)*2+2) = F_global((idx1-1)*2+2) - weight/2;
                        F_global((idx2-1)*2+2) = F_global((idx2-1)*2+2) - weight/2;
                    end
                end
            end
        end
    end
    
    % 4. Assemble Mesh Elements (CST) - Only if not rigidJoints for simplicity
    numMesh = height(meshElements);
    results.meshStresses = cell(numMesh, 1);
    results.meshStrains = cell(numMesh, 1);
    
    if ~rigidJoints
        for i = 1:numMesh
            el = meshElements(i, :);
            if iscell(el.Node_List), nodeIds = str2num(el.Node_List{1});
            elseif ischar(el.Node_List), nodeIds = str2num(el.Node_List);
            else, nodeIds = el.Node_List; end
            if isempty(nodeIds), continue; end
            for j = 2:(length(nodeIds)-1)
                triNodeIds = [nodeIds(1), nodeIds(j), nodeIds(j+1)];
                if ~isKey(nodeMap, triNodeIds(1)) || ~isKey(nodeMap, triNodeIds(2)) || ~isKey(nodeMap, triNodeIds(3)), continue; end
                idxs = [nodeMap(triNodeIds(1)), nodeMap(triNodeIds(2)), nodeMap(triNodeIds(3))];
                n1 = nodes(idxs(1), :); n2 = nodes(idxs(2), :); n3 = nodes(idxs(3), :);
                Area = 0.5 * abs(n1.X_Coord*(n2.Y_Coord - n3.Y_Coord) + n2.X_Coord*(n3.Y_Coord - n1.Y_Coord) + n3.X_Coord*(n1.Y_Coord - n2.Y_Coord));
                if Area < 1e-6, continue; end
                b = [n2.Y_Coord-n3.Y_Coord; n3.Y_Coord-n1.Y_Coord; n1.Y_Coord-n2.Y_Coord];
                gamma = [n3.X_Coord-n2.X_Coord; n1.X_Coord-n3.X_Coord; n2.X_Coord-n1.X_Coord];
                B = (1/(2*Area)) * [b(1), 0, b(2), 0, b(3), 0; 0, gamma(1), 0, gamma(2), 0, gamma(3); gamma(1), b(1), gamma(2), b(2), gamma(3), b(3)];
                D = (el.Youngs_Modulus / (1 - el.Poissons_Ratio^2)) * [1, el.Poissons_Ratio, 0; el.Poissons_Ratio, 1, 0; 0, 0, (1-el.Poissons_Ratio)/2];
                Ke = B' * D * B * el.Thickness * Area;
                dofs = [idxs(1)*2-1, idxs(1)*2, idxs(2)*2-1, idxs(2)*2, idxs(3)*2-1, idxs(3)*2];
                K_global(dofs, dofs) = K_global(dofs, dofs) + Ke;
                if ismember('Density', meshElements.Properties.VariableNames)
                    dVal = el.Density;
                    if ~isnan(dVal)
                        mass = dVal * Area * el.Thickness * 1e-9;
                        totalMass = totalMass + mass;
                        centroid = [(n1.X_Coord + n2.X_Coord + n3.X_Coord)/3, (n1.Y_Coord + n2.Y_Coord + n3.Y_Coord)/3];
                        weightedPos = weightedPos + mass * centroid;
                        if ~neglectSelfWeight
                            weight = mass * g;
                            F_global(idxs(1)*2) = F_global(idxs(1)*2) - weight/3;
                            F_global(idxs(2)*2) = F_global(idxs(2)*2) - weight/3;
                            F_global(idxs(3)*2) = F_global(idxs(3)*2) - weight/3;
                        end
                    end
                end
            end
        end
    end
    
    if totalMass > 0
        results.centerOfMass = weightedPos / totalMass;
        results.totalMass = totalMass;
    end

    % 5. External Forces
    for i = 1:numNodes
        if rigidJoints
            F_global((i-1)*3+1) = F_global((i-1)*3+1) + nodes.Force_X(i);
            F_global((i-1)*3+2) = F_global((i-1)*3+2) + nodes.Force_Y(i);
            F_global((i-1)*3+3) = F_global((i-1)*3+3) + nodes.Moment_Mz(i);
        else
            F_global(i*2-1) = F_global(i*2-1) + nodes.Force_X(i);
            F_global(i*2) = F_global(i*2) + nodes.Force_Y(i);
        end
    end
    
    % 6. Boundary Conditions
    fixedDOFs = [];
    for i = 1:numNodes
        if rigidJoints
            if nodes.Fixed_X(i), fixedDOFs = [fixedDOFs, (i-1)*3+1]; end
            if nodes.Fixed_Y(i), fixedDOFs = [fixedDOFs, (i-1)*3+2]; end
            if nodes.Fixed_Rz(i), fixedDOFs = [fixedDOFs, (i-1)*3+3]; end
        else
            if nodes.Fixed_X(i), fixedDOFs = [fixedDOFs, i*2-1]; end
            if nodes.Fixed_Y(i), fixedDOFs = [fixedDOFs, i*2]; end
        end
    end
    
    freeDOFs = setdiff(1:numDOFs, fixedDOFs);
    if ~isempty(freeDOFs)
        K_free = K_global(freeDOFs, freeDOFs);
        cK = cond(K_free);
        if isnan(cK) || isinf(cK) || cK > 1e15
            error('Structural Instability: The model is unstable or lacks sufficient supports. Ensure all nodes are connected to elements and the structure is properly constrained.');
        end
        results.displacements(freeDOFs) = K_free \ F_global(freeDOFs);
    end
    results.reactions = K_global * results.displacements - F_global;
    
    % 9. Post-process Elements
    results.memberForces = zeros(numTruss, 1);
    results.memberStresses = zeros(numTruss, 1);
    results.memberStrains = zeros(numTruss, 1);
    results.memberCT = cell(numTruss, 1);
    results.memberMoments_1 = zeros(numTruss, 1);
    results.memberMoments_2 = zeros(numTruss, 1);
    
    for i = 1:numTruss
        el = elements(i, :);
        if ~isKey(nodeMap, el.Node_1) || ~isKey(nodeMap, el.Node_2), continue; end
        idx1 = nodeMap(el.Node_1); idx2 = nodeMap(el.Node_2);
        n1 = nodes(idx1, :); n2 = nodes(idx2, :);
        L = sqrt((n2.X_Coord - n1.X_Coord)^2 + (n2.Y_Coord - n1.Y_Coord)^2);
        if L < 1e-6, continue; end
        c = (n2.X_Coord - n1.X_Coord) / L; s = (n2.Y_Coord - n1.Y_Coord) / L;
        
        if rigidJoints
            u_e = results.displacements([(idx1-1)*3+1:(idx1-1)*3+3, (idx2-1)*3+1:(idx2-1)*3+3]);
            T = [c s 0 0 0 0; -s c 0 0 0 0; 0 0 1 0 0 0; 0 0 0 c s 0; 0 0 0 -s c 0; 0 0 0 0 0 1];
            u_local = T * u_e;
            
            axial_strain = (u_local(4) - u_local(1)) / L;
            axial_force = (el.Youngs_Modulus * el.Area) * axial_strain;
            results.memberForces(i) = axial_force;
            results.memberStresses(i) = axial_force / el.Area;
            results.memberStrains(i) = axial_strain;
            
            % Moments at ends
            E = el.Youngs_Modulus; I = el.Inertia_I;
            m1 = (E*I/L^2) * (-6*u_local(2) - 4*L*u_local(3) + 6*u_local(5) - 2*L*u_local(6));
            m2 = (E*I/L^2) * (-6*u_local(2) - 2*L*u_local(3) + 6*u_local(5) - 4*L*u_local(6));
            results.memberMoments_1(i) = m1;
            results.memberMoments_2(i) = m2;
        else
            u_e = results.displacements([(idx1-1)*2+1:(idx1-1)*2+2, (idx2-1)*2+1:(idx2-1)*2+2]);
            deltaL = (u_e(3)-u_e(1))*c + (u_e(4)-u_e(2))*s;
            strain = deltaL / L;
            force = (el.Youngs_Modulus * el.Area) * strain;
            results.memberForces(i) = force;
            results.memberStresses(i) = force / el.Area;
            results.memberStrains(i) = strain;
        end
        
        % Tension/Compression indicator
        if results.memberForces(i) > 1e-6
            results.memberCT{i} = 'T';
        elseif results.memberForces(i) < -1e-6
            results.memberCT{i} = 'C';
        else
            results.memberCT{i} = '-';
        end
    end

    % 10. Post-process Mesh
    if numMesh > 0 && ~rigidJoints
        for i = 1:numMesh
            el = meshElements(i, :);
            if iscell(el.Node_List), nodeIds = str2num(el.Node_List{1});
            elseif ischar(el.Node_List), nodeIds = str2num(el.Node_List);
            else, nodeIds = el.Node_List; end
            
            if isempty(nodeIds), continue; end
            
            triStresses = [];
            triStrains = [];
            for j = 2:(length(nodeIds)-1)
                if j+1 > length(nodeIds), break; end
                triNodeIds = [nodeIds(1), nodeIds(j), nodeIds(j+1)];
                
                if ~isKey(nodeMap, triNodeIds(1)) || ~isKey(nodeMap, triNodeIds(2)) || ~isKey(nodeMap, triNodeIds(3))
                    continue;
                end
                
                idxs = [nodeMap(triNodeIds(1)), nodeMap(triNodeIds(2)), nodeMap(triNodeIds(3))];
                n1 = nodes(idxs(1), :); n2 = nodes(idxs(2), :); n3 = nodes(idxs(3), :);
                Area = 0.5 * abs(n1.X_Coord*(n2.Y_Coord - n3.Y_Coord) + n2.X_Coord*(n3.Y_Coord - n1.Y_Coord) + n3.X_Coord*(n1.Y_Coord - n2.Y_Coord));
                if Area < 1e-6, continue; end
                
                b = [n2.Y_Coord-n3.Y_Coord; n3.Y_Coord-n1.Y_Coord; n1.Y_Coord-n2.Y_Coord];
                gamma = [n3.X_Coord-n2.X_Coord; n1.X_Coord-n3.X_Coord; n2.X_Coord-n1.X_Coord];
                B = (1/(2*Area)) * [b(1), 0, b(2), 0, b(3), 0; 0, gamma(1), 0, gamma(2), 0, gamma(3); gamma(1), b(1), gamma(2), b(2), gamma(3), b(3)];
                D = (el.Youngs_Modulus / (1 - el.Poissons_Ratio^2)) * [1, el.Poissons_Ratio, 0; el.Poissons_Ratio, 1, 0; 0, 0, (1-el.Poissons_Ratio)/2];
                
                u_full = results.displacements;
                u_e = [u_full(idxs(1)*2-1); u_full(idxs(1)*2); u_full(idxs(2)*2-1); u_full(idxs(2)*2); u_full(idxs(3)*2-1); u_full(idxs(3)*2)];
                epsilon = B * u_e;
                sigma = D * epsilon;
                
                sx = sigma(1); sy = sigma(2); txy = sigma(3);
                vm = sqrt(sx^2 - sx*sy + sy^2 + 3*txy^2);
                triStresses = [triStresses; sx, sy, txy, vm];
                triStrains = [triStrains; epsilon'];
            end
            results.meshStresses{i} = triStresses;
            results.meshStrains{i} = triStrains;
        end
    end
end
