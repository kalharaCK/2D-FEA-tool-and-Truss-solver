classdef TrussSolver2D_App < matlab.apps.AppBase

    % Properties that correspond to app components
    properties (Access = public)
        UIFigure      matlab.ui.Figure
        LeftPanel     matlab.ui.container.Panel
        RightPanel    matlab.ui.container.Panel
        NodesTable    matlab.ui.control.Table
        ElementsTable matlab.ui.control.Table
        MeshTable     matlab.ui.control.Table
        RunButton     matlab.ui.control.Button
        LoadButton    matlab.ui.control.Button
        LoadTrussBtn  matlab.ui.control.Button
        AddNodeBtn    matlab.ui.control.Button
        RemNodeBtn    matlab.ui.control.Button
        AddElemBtn    matlab.ui.control.Button
        RemElemBtn    matlab.ui.control.Button
        AddMeshBtn    matlab.ui.control.Button
        RemMeshBtn    matlab.ui.control.Button
        ConfigPanel   matlab.ui.container.Panel
        GravityEdit   matlab.ui.control.NumericEditField
        NeglectWeight matlab.ui.control.CheckBox
        RigidJoints   matlab.ui.control.CheckBox
        UIAxes        matlab.ui.control.UIAxes
        TabGroup      matlab.ui.container.TabGroup
        VisualTab     matlab.ui.container.Tab
        NodalTab      matlab.ui.container.Tab
        ElemTab       matlab.ui.container.Tab
        MeshResTab    matlab.ui.container.Tab
        ReactTab      matlab.ui.container.Tab
        NodalResultsTable matlab.ui.control.Table
        ElemResultsTable  matlab.ui.control.Table
        MeshResultsTable  matlab.ui.control.Table
        ReactResultsTable matlab.ui.control.Table
        ScaleSlider   matlab.ui.control.Slider
    end

    % Private Properties for FEA Data
    properties (Access = private)
        Nodes         table
        Elements      table
        MeshElements  table
        Results       struct
    end

    % Callbacks that handle component events
    methods (Access = private)

        % Code that executes after component creation
        function startupFcn(app)
            % Initialize with Example Data
            [app.Nodes, app.Elements, app.MeshElements] = loadExample();
            
            % Populate Tables
            app.NodesTable.Data = app.Nodes;
            app.ElementsTable.Data = app.Elements;
            app.MeshTable.Data = app.MeshElements;
            
            % Initial Plot
            plotStructure(app.UIAxes, app.Nodes, app.Elements, app.MeshElements);
        end

        % Button pushed function: RunButton
        function RunButtonPushed(app, event)
            % Clear previous results from tables and struct
            app.NodalResultsTable.Data = [];
            app.ElemResultsTable.Data = [];
            app.MeshResultsTable.Data = [];
            app.ReactResultsTable.Data = [];
            app.Results = struct();
            
            try
                % Sync data from tables
                app.Nodes = app.NodesTable.Data;
                app.Elements = app.ElementsTable.Data;
                app.MeshElements = app.MeshTable.Data;
                
                % Check for duplicate Node IDs
                if length(unique(app.Nodes.ID)) < height(app.Nodes)
                    error('Duplicate Node IDs detected. Each node must have a unique ID.');
                end
                
                % Call the FEA Engine
                g = app.GravityEdit.Value;
                neglect = app.NeglectWeight.Value;
                rigid = app.RigidJoints.Value;
                app.Results = solveFEA(app.Nodes, app.Elements, app.MeshElements, g, neglect, rigid);
                
                if isempty(app.Results) || ~isfield(app.Results, 'displacements') || isempty(app.Results.displacements)
                    uialert(app.UIFigure, 'No results generated. Check your model definition.', 'Warning');
                    return;
                end

                % Update Visualization
                plotStructure(app.UIAxes, app.Nodes, app.Elements, app.MeshElements, ...
                    app.Results, app.ScaleSlider.Value, g, neglect, rigid);
                
                % Display Nodal Results
                if rigid
                    app.NodalResultsTable.Data = table(app.Nodes.ID, ...
                        app.Results.displacements(1:3:end), ...
                        app.Results.displacements(2:3:end), ...
                        app.Results.displacements(3:3:end), ...
                        'VariableNames', {'NodeID', 'UX_mm', 'UY_mm', 'RZ_rad'});
                else
                    app.NodalResultsTable.Data = table(app.Nodes.ID, ...
                        app.Results.displacements(1:2:end), ...
                        app.Results.displacements(2:2:end), ...
                        'VariableNames', {'NodeID', 'UX_mm', 'UY_mm'});
                end
                
                % Display Element Results (Truss/Frame)
                if ~isempty(app.Elements)
                    if rigid
                        app.ElemResultsTable.Data = table(app.Elements.ID, ...
                            app.Results.memberForces, ...
                            app.Results.memberStresses, ...
                            app.Results.memberMoments_1, ...
                            app.Results.memberMoments_2, ...
                            'VariableNames', {'ElemID', 'Axial_N', 'Stress_MPa', 'M1_Nmm', 'M2_Nmm'});
                    else
                        app.ElemResultsTable.Data = table(app.Elements.ID, ...
                            app.Results.memberForces, ...
                            app.Results.memberStresses, ...
                            app.Results.memberStrains, ...
                            app.Results.memberCT, ...
                            'VariableNames', {'ElemID', 'Force_N', 'Stress_MPa', 'Strain', 'C_T'});
                    end
                end
                
                % Display Mesh Results
                meshData = [];
                if ~isempty(app.MeshElements)
                    for i = 1:height(app.MeshElements)
                        if i > length(app.Results.meshStresses), break; end
                        stresses = app.Results.meshStresses{i};
                        if ~isempty(stresses)
                            maxVM = max(stresses(:, 4));
                            avgVM = mean(stresses(:, 4));
                            meshData = [meshData; app.MeshElements.ID(i), maxVM, avgVM];
                        end
                    end
                end
                if ~isempty(meshData)
                    app.MeshResultsTable.Data = table(meshData(:,1), meshData(:,2), meshData(:,3), ...
                        'VariableNames', {'MeshID', 'Max_VonMises_MPa', 'Avg_VonMises_MPa'});
                else
                    app.MeshResultsTable.Data = [];
                end
                
                % Display Reactions
                isFixed = app.Nodes.Fixed_X | app.Nodes.Fixed_Y | (rigid & app.Nodes.Fixed_Rz);
                if any(isFixed)
                    reactNodes = app.Nodes.ID(isFixed);
                    reactIndices = find(isFixed);
                    if rigid
                        rx = app.Results.reactions(reactIndices*3-2);
                        ry = app.Results.reactions(reactIndices*3-1);
                        rm = app.Results.reactions(reactIndices*3);
                        app.ReactResultsTable.Data = table(reactNodes, rx, ry, rm, ...
                            'VariableNames', {'NodeID', 'Rx_N', 'Ry_N', 'Mz_Nmm'});
                    else
                        rx = app.Results.reactions(reactIndices*2-1);
                        ry = app.Results.reactions(reactIndices*2);
                        app.ReactResultsTable.Data = table(reactNodes, rx, ry, ...
                            'VariableNames', {'NodeID', 'Rx_N', 'Ry_N'});
                    end
                end
                
                uialert(app.UIFigure, 'Simulation Completed Successfully!', 'Success', 'Icon', 'info');
            catch ME
                uialert(app.UIFigure, ME.message, 'Simulation Error', 'Icon', 'error');
            end
        end

        % Button pushed function: LoadButton
        function LoadButtonPushed(app, event)
            [app.Nodes, app.Elements, app.MeshElements] = loadExample('mesh');
            app.NodesTable.Data = app.Nodes;
            app.ElementsTable.Data = app.Elements;
            app.MeshTable.Data = app.MeshElements;
            app.Results = struct(); % Clear results
            app.RigidJoints.Value = false; % Mesh works best without rigid joints
            plotStructure(app.UIAxes, app.Nodes, app.Elements, app.MeshElements);
        end

        % Button pushed function: LoadTrussBtn
        function LoadTrussBtnPushed(app, event)
            [app.Nodes, app.Elements, app.MeshElements] = loadExample('truss');
            app.NodesTable.Data = app.Nodes;
            app.ElementsTable.Data = app.Elements;
            app.MeshTable.Data = app.MeshElements;
            app.Results = struct(); % Clear results
            app.RigidJoints.Value = false; % Default to truss mode
            plotStructure(app.UIAxes, app.Nodes, app.Elements, app.MeshElements);
        end

        % Add Node Button
        function AddNodeBtnPushed(app, event)
            newID = 1;
            if ~isempty(app.NodesTable.Data)
                newID = max(app.NodesTable.Data.ID) + 1;
            end
            newRow = table(newID, 0, 0, 0, 0, 0, false, false, false, ...
                'VariableNames', {'ID', 'X_Coord', 'Y_Coord', 'Force_X', 'Force_Y', 'Moment_Mz', 'Fixed_X', 'Fixed_Y', 'Fixed_Rz'});
            app.NodesTable.Data = [app.NodesTable.Data; newRow];
        end

        % Remove Node Button
        function RemNodeBtnPushed(app, event)
            if ~isempty(app.NodesTable.Data)
                app.NodesTable.Data(end, :) = [];
            end
        end

        % Add Element Button
        function AddElemBtnPushed(app, event)
            newID = 1;
            if ~isempty(app.ElementsTable.Data)
                newID = max(app.ElementsTable.Data.ID) + 1;
            end
            newRow = table(newID, 1, 2, 200000, 100, 833.3, 7850, ...
                'VariableNames', {'ID', 'Node_1', 'Node_2', 'Youngs_Modulus', 'Area', 'Inertia_I', 'Density'});
            app.ElementsTable.Data = [app.ElementsTable.Data; newRow];
        end

        % Remove Element Button
        function RemElemBtnPushed(app, event)
            if ~isempty(app.ElementsTable.Data)
                app.ElementsTable.Data(end, :) = [];
            end
        end

        % Add Mesh Button
        function AddMeshBtnPushed(app, event)
            newID = 1;
            if ~isempty(app.MeshTable.Data)
                newID = max(app.MeshTable.Data.ID) + 1;
            end
            newRow = table(newID, {'1,2,3'}, 200000, 0.3, 1, 7850, ...
                'VariableNames', {'ID', 'Node_List', 'Youngs_Modulus', 'Poissons_Ratio', 'Thickness', 'Density'});
            app.MeshTable.Data = [app.MeshTable.Data; newRow];
        end

        % Remove Mesh Button
        function RemMeshBtnPushed(app, event)
            if ~isempty(app.MeshTable.Data)
                app.MeshTable.Data(end, :) = [];
            end
        end

        % Value changed function: ScaleSlider
        function ScaleSliderValueChanged(app, event)
            if isfield(app.Results, 'displacements')
                plotStructure(app.UIAxes, app.NodesTable.Data, app.ElementsTable.Data, app.MeshTable.Data, ...
                    app.Results, app.ScaleSlider.Value, app.GravityEdit.Value, app.NeglectWeight.Value, app.RigidJoints.Value);
            end
        end

        % Callback for configuration changes
        function ConfigChanged(app, event)
            % Clear stale results when config changes to avoid confusion
            app.Results = struct();
            app.NodalResultsTable.Data = [];
            app.ElemResultsTable.Data = [];
            app.MeshResultsTable.Data = [];
            app.ReactResultsTable.Data = [];
            
            % Update plot labels (CoM vs CoG) immediately
            plotStructure(app.UIAxes, app.NodesTable.Data, app.ElementsTable.Data, app.MeshTable.Data, ...
                app.Results, app.ScaleSlider.Value, app.GravityEdit.Value, app.NeglectWeight.Value, app.RigidJoints.Value);
        end
    end

    % Component initialization
    methods (Access = private)

        % Create UIFigure and components
        function createComponents(app)
            % Create UIFigure and hide until all components are created
            app.UIFigure = uifigure('Name', 'TrussSolver 2D: Professional FEA', 'Position', [100 100 1200 900]);

            % Create Panels
            app.LeftPanel = uipanel(app.UIFigure, 'Title', 'Structural Definition', 'Position', [10 10 420 880]);
            app.RightPanel = uipanel(app.UIFigure, 'Title', 'Visualization & Results', 'Position', [440 10 750 880]);

            % --- Nodes Section ---
            uilabel(app.LeftPanel, 'Text', 'Nodes (X, Y, Fx, Fy, Mz, FixX, FixY, FixRz)', 'Position', [10 810 300 20]);
            app.NodesTable = uitable(app.LeftPanel, 'Position', [10 630 400 175], 'ColumnEditable', true);
            app.NodesTable.ColumnName = {'ID', 'X (mm)', 'Y (mm)', 'Fx (N)', 'Fy (N)', 'Mz (Nmm)', 'Fix X', 'Fix Y', 'Fix Rz'};
            app.AddNodeBtn = uibutton(app.LeftPanel, 'Text', '+ Node', 'Position', [10 595 80 25], 'ButtonPushedFcn', @(btn,event) AddNodeBtnPushed(app, event));
            app.RemNodeBtn = uibutton(app.LeftPanel, 'Text', '- Node', 'Position', [100 595 80 25], 'ButtonPushedFcn', @(btn,event) RemNodeBtnPushed(app, event));

            % --- Elements Section ---
            uilabel(app.LeftPanel, 'Text', 'Elements (Node1, Node2, E, A, I, Rho)', 'Position', [10 575 300 20]);
            app.ElementsTable = uitable(app.LeftPanel, 'Position', [10 425 400 145], 'ColumnEditable', true);
            app.ElementsTable.ColumnName = {'ID', 'Node 1', 'Node 2', 'E (MPa)', 'Area (mm²)', 'Inertia (mm⁴)', 'Rho (kg/m³)'};
            app.AddElemBtn = uibutton(app.LeftPanel, 'Text', '+ Element', 'Position', [10 390 100 25], 'ButtonPushedFcn', @(btn,event) AddElemBtnPushed(app, event));
            app.RemElemBtn = uibutton(app.LeftPanel, 'Text', '- Element', 'Position', [120 390 100 25], 'ButtonPushedFcn', @(btn,event) RemElemBtnPushed(app, event));

            % --- Mesh Section ---
            uilabel(app.LeftPanel, 'Text', 'Mesh Elements (Nodes: "1,2,3", E, v, t, Rho)', 'Position', [10 360 300 20]);
            app.MeshTable = uitable(app.LeftPanel, 'Position', [10 200 400 155], 'ColumnEditable', true);
            app.MeshTable.ColumnName = {'ID', 'Nodes', 'E (MPa)', 'v', 't (mm)', 'Rho (kg/m³)'};
            app.AddMeshBtn = uibutton(app.LeftPanel, 'Text', '+ Mesh', 'Position', [10 165 100 25], 'ButtonPushedFcn', @(btn,event) AddMeshBtnPushed(app, event));
            app.RemMeshBtn = uibutton(app.LeftPanel, 'Text', '- Mesh', 'Position', [120 165 100 25], 'ButtonPushedFcn', @(btn,event) RemMeshBtnPushed(app, event));

            % --- Example Buttons ---
            app.LoadButton = uibutton(app.LeftPanel, 'Text', 'LOAD MESH EXAMPLE', 'Position', [10 125 195 30], ...
                'ButtonPushedFcn', @(btn,event) LoadButtonPushed(app, event));
            app.LoadTrussBtn = uibutton(app.LeftPanel, 'Text', 'LOAD TRUSS EXAMPLE', 'Position', [215 125 195 30], ...
                'ButtonPushedFcn', @(btn,event) LoadTrussBtnPushed(app, event));

            % --- Global Buttons ---
            app.ConfigPanel = uipanel(app.LeftPanel, 'Title', 'Configuration', 'Position', [10 65 400 55]);
            uilabel(app.ConfigPanel, 'Text', 'g:', 'Position', [10 5 20 20]);
            app.GravityEdit = uieditfield(app.ConfigPanel, 'numeric', 'Position', [30 5 50 22], 'Value', 9.81, ...
                'ValueChangedFcn', @(ed,event) ConfigChanged(app, event));
            app.NeglectWeight = uicheckbox(app.ConfigPanel, 'Text', 'Neglect Weight', 'Position', [95 5 110 22], ...
                'ValueChangedFcn', @(cb,event) ConfigChanged(app, event));
            app.RigidJoints = uicheckbox(app.ConfigPanel, 'Text', 'Rigid Joints', 'Position', [215 5 100 22], ...
                'ValueChangedFcn', @(cb,event) ConfigChanged(app, event));

            app.RunButton = uibutton(app.LeftPanel, 'Text', 'RUN SOLVER', 'Position', [10 5 400 55], ...
                'BackgroundColor', [0.2 0.8 0.2], 'FontWeight', 'bold', 'FontSize', 16, 'ButtonPushedFcn', @(btn,event) RunButtonPushed(app, event));

            % --- Right Panel Tabs ---
            app.TabGroup = uitabgroup(app.RightPanel, 'Position', [10 10 730 850]);
            app.VisualTab = uitab(app.TabGroup, 'Title', 'Visualization');
            app.NodalTab = uitab(app.TabGroup, 'Title', 'Nodal Results');
            app.ElemTab = uitab(app.TabGroup, 'Title', 'Element Results');
            app.MeshResTab = uitab(app.TabGroup, 'Title', 'Mesh Results');
            app.ReactTab = uitab(app.TabGroup, 'Title', 'Reactions');

            % Visualization Tab
            app.UIAxes = uiaxes(app.VisualTab, 'Position', [10 100 710 700]);
            title(app.UIAxes, 'Structural Model Visualization');
            app.ScaleSlider = uislider(app.VisualTab, 'Position', [100 50 500 3], 'Limits', [1 1000], 'Value', 100, ...
                'ValueChangedFcn', @(sld,event) ScaleSliderValueChanged(app, event));
            uilabel(app.VisualTab, 'Text', 'Deformation Scale Factor', 'Position', [100 70 200 20]);

            % Nodal Results Tab
            app.NodalResultsTable = uitable(app.NodalTab, 'Position', [10 10 710 800]);
            app.NodalResultsTable.ColumnName = {'Node ID', 'UX (mm)', 'UY (mm)'};

            % Element Results Tab
            app.ElemResultsTable = uitable(app.ElemTab, 'Position', [10 10 710 800]);
            app.ElemResultsTable.ColumnName = {'Elem ID', 'Force (N)', 'Stress (MPa)', 'Strain', 'C/T'};

            % Mesh Results Tab
            app.MeshResultsTable = uitable(app.MeshResTab, 'Position', [10 10 710 800]);
            app.MeshResultsTable.ColumnName = {'Mesh ID', 'Max VM (MPa)', 'Avg VM (MPa)'};

            % Reactions Tab
            app.ReactResultsTable = uitable(app.ReactTab, 'Position', [10 10 710 800]);
            app.ReactResultsTable.ColumnName = {'Node ID', 'Rx (N)', 'Ry (N)'};
        end
    end

    % App creation and deletion
    methods (Access = public)
        % Construct app
        function app = TrussSolver2D_App
            % Create UI components
            createComponents(app)
            % Execute the startup function
            startupFcn(app)
            if nargout == 0, clear app, end
        end
    end
end
