classdef TurningTool < handle
    
    % Creates and stores a simple OD turning tool object.
    %The Class contains 3 main things:
    %   A struct with defined tool parameters
    %   Anon functions defining the leading and relief edges
    %   Discretized arrays of the tool leading and relief edges
    
    properties
        %Input Parameters
        toolParams

        %Anon functions and bounds describing the leading/trailing edges
        %(not the radius)
        leadingEdge
        leadingEdgeBounds
        reliefEdge
        reliefEdgeBounds
        
        %Discretized arrays (size: Nx3) containing the radial position,
        %tool leading and trailing edges. 
        toolRadCenter
        toolControlCenter

    end

    methods
        %Class constructor
        function obj = TurningTool(toolParams)
            %Constructs an instance of the class given a struct with:
            %   leadAngle, Angle of the Cutting insert leading edge, Radians
            %   reliefAngle, Angle of the Cutting insert trailing edge, Radians
            %   noseRadius, radius of the tip of the cutting tool, Meters
            %   maxDepth, Max cutting depth of the insert, Meters (Too lazy to use the IC...)
            %   discretizationStep, Element Size of the Tool Tip, Meters
            %   rakeAngle, Degrees
            %   kfc, Tangential Cutting Force Coef, N/m^2
            %   kff, Feed Cutting Force Coef, N/m^2
            %   kft, N/m^2
        
            %Save the input params to the class
            obj.toolParams = toolParams;

            %Generate the Functions:
            obj.regenerateToolFunctions();

            %Generate the Arrays
            obj.regenerateToolArrays();

        end
        
        % Initializes the leading and relief edge functions and their
        % bounds.
        function regenerateToolFunctions(obj)
            %Assume (0,0) is the center of the Nose radius

            %Step 1: Find the Nose Radius Tangent Points
            %Leading Edge intersects at:
            leadZ = obj.toolParams.noseRadius * cos(pi + obj.toolParams.leadAngle);
            leadX = obj.toolParams.noseRadius * sin(pi + obj.toolParams.leadAngle);
        
            %Trailing Edge intersects at:
            reliefZ = obj.toolParams.noseRadius * cos((-pi/2) + obj.toolParams.reliefAngle);
            reliefX = obj.toolParams.noseRadius * sin((-pi/2) + obj.toolParams.reliefAngle);

            %Step 2: Write the parameterized equation for each part of the cutting edge:
            %Input: x (radial lathe coordinate), Output: z (axial lathe coordinate)
            obj.leadingEdge = @(x) tan(pi - obj.toolParams.leadAngle) * (x - leadX) + leadZ;
            obj.reliefEdge = @(x) tan((pi/2) - obj.toolParams.reliefAngle) * (x - reliefX) + reliefZ;
            
            %Step 3: Define the Leading and relief edge bounds
            obj.leadingEdgeBounds = [leadX, obj.toolParams.maxDepth - obj.toolParams.noseRadius];
            obj.reliefEdgeBounds = [reliefX, obj.toolParams.maxDepth - obj.toolParams.noseRadius];

        end

        %Generates the Tool arrays from the edge functions and bounds
        function regenerateToolArrays(obj)
            
            %Generate the radial (Cut Depth) array and empty edge arrays
            X = (-obj.toolParams.noseRadius:obj.toolParams.discretizationStep:obj.leadingEdgeBounds(2))';
            
            obj.toolRadCenter = [X, zeros(length(X),2)];
            
            %Iterate over the array 
            for i = 1:length(X)
                
                %Leading Edge:
                if X(i) < obj.leadingEdgeBounds(1)
                    %Compute using the radius
                    obj.toolRadCenter(i,2) = -obj.toolParams.noseRadius * sin(acos(X(i)/obj.toolParams.noseRadius));
                else
                    %Compute using the linear edge
                    obj.toolRadCenter(i,2) = obj.leadingEdge(X(i));
                end

                %Relief Edge:
                %Leading Edge:
                if X(i) < obj.reliefEdgeBounds(1)
                    %Compute using the radius
                    obj.toolRadCenter(i,3) = obj.toolParams.noseRadius * sin(acos(X(i)/obj.toolParams.noseRadius));
                else
                    %Compute using the linear edge
                    obj.toolRadCenter(i,3) = obj.reliefEdge(X(i));
                end

            end

            %Store the shifted array
            obj.toolControlCenter = obj.toolRadCenter;

            %Shift up so the radius tip is at 0,0
            obj.toolControlCenter(:,1) = obj.toolControlCenter(:,1) + obj.toolParams.noseRadius;

            %If we have a negative lead angle, shift everything right
            if obj.toolParams.leadAngle < 0
                obj.toolControlCenter(:,2:end) = obj.toolControlCenter(:,2:end) + obj.toolParams.noseRadius;
            end

        end

        %Function for calculating the tool cutting Force
        function cuttingForceXYZ = calculateTurningForce(obj, u_t, u_tau, d_nom, fpr, debug_plot)

            discStep = obj.toolParams.discretizationStep;
            
            %We want to integrate over the depth of the chip:
            currentDepth = d_nom + u_t;
            depthIdx = 1 + round(currentDepth/discStep); %depth index is 1+ because idx 1 corresponds to depth of 0
        
            %If the current depth is negative (Tool is out of cut)
            %immediately return the zero vector:
            if depthIdx < 1
                cuttingForceXYZ = [0; 0; 0];
                return
            end

            %If the depthIdx is deeper than the tool, cap it at the tool,
            %this should only happen in extreme chatter case, so we don't
            %need to be toooo accurate?
            depthIdx = min(depthIdx,length(obj.toolControlCenter));

            %We need to know the difference in heights between new and old tool
            heightDiff = u_t - u_tau;
            idxShift = round(-heightDiff / discStep);
        
            %As outputs, we want the colwells approximation point and chip area:
            chipArea = 0;
            colwellsIdx = -1;
        
            %Save output to debug plot:
            if debug_plot
                plot_out = zeros(depthIdx,3);
                plot_out(:,1) = obj.toolControlCenter(1:depthIdx,1);
            end
        
            %Iterate from the tool tip to the current chip height
            %At each depth slice:
            for i = 1:depthIdx
        
                %1. Get the leading bound: leading edge of the tool at the current
                %timestep
                leadBound = obj.toolControlCenter(i,2) - fpr;
                
                %2. Get the trailing bound: Min of current tool trailing and prev
                %tool leading
                reliefBound = obj.toolControlCenter(i,3) - fpr;
                
                %   Prev tool leading has indices shifted
                %   if statement prevents problem with negative indices
                if (i + idxShift > 0)
                    oldLeadBound = obj.toolControlCenter(i+idxShift,2);
                else
                    oldLeadBound = 10^30;
                end
                
                trailBound = min(reliefBound,oldLeadBound);
                
                minEdge = 1;
                if oldLeadBound < reliefBound
                    minEdge = 2;
                end

                %3. Calculate the difference between bounds and add to sum
                chipWidth = trailBound - leadBound;
        
                %   Check if the difference is positive, set to 0 if not. This
                %   prevents a low feedrate edgecase
                if chipWidth < 0
                    chipWidth = 0;
                end
        
                %   Add current chip area to the running sum
                chipArea = chipArea + chipWidth * discStep;
        
                %4. Check for tool tip intersection for colwell's approximation,
                %save that idx
                if colwellsIdx == -1 && minEdge == 2
                    colwellsIdx = i;
                end
        
                %Save all points to an array if we are going to plot them:
                if debug_plot
                    plot_out(i,2:3) = [leadBound,trailBound];
                end
        
            end
        
            %Calculate the length and angle of the colwells Chord:
            chordStart = [obj.toolControlCenter(depthIdx,2) - fpr, depthIdx * discStep]; %m
            chordEnd = [obj.toolControlCenter(max(colwellsIdx-1,1), 3) - fpr, (colwellsIdx-2) * discStep]; %m, -2 on the height because idx 1 is 0 height... Pretty hacky to have max(c-1,1) but idk...
        
            chordLength = sqrt(((chordStart(1)-chordEnd(1))^2) + ((chordStart(2) - chordEnd(2)^2)));
            chordAngle = atan((chordStart(2) - chordEnd(2)) / (chordStart(1) - chordEnd(1))); %using atan instead of atan2 here because the angle is measured from -pi on the unit circle...
            
            %Cutting forces Rotation Matrix:
            rot = [cos(chordAngle), sin(chordAngle), 0;...
                   -sin(chordAngle), cos(chordAngle),0;...
                   0,                0,              1;];
        
            %Calculate cutting forces from Eqn 4-3 in Eynian Mahdi 2010 Thesis (Pg 49)
            cuttingForceXYZ = rot' * obj.toolParams.cuttingForceCoeffs * [1; chordLength; chipArea]; %Transpose of rot matrix is used since we are changing coordinate frames...
        
            %Plot chip and Colwell chord:
            if debug_plot
                f = figure(20);
                clf(f);
                plot(plot_out(:,2),plot_out(:,1));
                hold on;
                plot(plot_out(:,3),plot_out(:,1));
                plot([chordStart(1),chordEnd(1)],[chordStart(2),chordEnd(2)]);
                axis("equal");
            end
        
        end

    end
    
end