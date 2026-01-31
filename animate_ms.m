%Make an animated Gif style plot of the mode shape
%Write this as a function so we can call it to animate an arbitrary modal
%vibration vector:
function frames = animate_ms(input_ms, modal_disp_vec, plotnum)

    %Unpack the input struct:
    
    %Modal info
    m_points = input_ms.m_points;
    n_modes = input_ms.n_modes;
    A_ic = input_ms.A;
    theta_ic = input_ms.theta;
    i_c = input_ms.lobes;
    
    %Plot info:
    nom_radius = input_ms.plotting.radius;
    gain = input_ms.plotting.gain;
    line_width = input_ms.plotting.line_width;
    line_color = input_ms.plotting.color;

    %Turning info:
    input_ms.turning.w_spindle = 0; %TODO: make the MS Spin

    %Generate the Interpolated Mode shape matrix
    %This Should be a M row x N column matrix, where M is the number of
    %segments we interpolate the tube circumference into, and N is the
    %number of modes.
    U_ms = zeros(m_points,n_modes); %Output Mode Shape matrix
    k_vec = (1:1:m_points)'; %Vector of points to discretize
    theta_vec = (k_vec-1) * (2*pi/m_points); %Vector of discretized spindle positions

    for i = 1:n_modes
        
        %Check if number of lobes is -1, if it is than make the mode shape
        %uniform:
        if i_c(i) == -1
            U_ms(:,i) = A_ic(i) * ones(size(theta_vec));
            continue
        end

        %Mode shape is a sinusoid with some phase, gain, and integer period
        U_ms(:,i) = A_ic(i) * cos(i_c(i) * theta_vec + theta_ic(i));

    end

    %Create an anon function to get the surface displacements from the
    %modal displacements:
    rad_disp = @(disp_row) nom_radius + gain * U_ms * disp_row;

    %Calculate the initial displacement
    r_disp = rad_disp(modal_disp_vec(1,:));

    %Create the plot and plot the first timestep
    f_handle = figure(plotnum);
    clf(f_handle);
    line_handle = polarplot(theta_vec,r_disp,"lineWidth",line_width,"Color",line_color);
    
    %Capture the initial frame and save it to an array of structs:
    frames(height(modal_disp_vec)) = struct('cdata',[],'colormap',[]);
    frames(1) = getframe(gcf);

    %Iterate over the rest of the modal displacements and generate the 
    for i = 2:height(modal_disp_vec)

        %Update the radial displacement
        r_disp = rad_disp(modal_disp_vec(i,:));
        
        %Update the polar line data
        set(line_handle, 'ThetaData', theta_vec); %TODO: Shift the theta values to "Spin" the mode shape?
        set(line_handle, 'RData', r_disp);

        %Redraw the curve
        drawnow();

        %Save the frame to the return array:
        frames(i) = getframe(gcf);

    end

end
