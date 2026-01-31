function [spindle_speeds,concatenated_cutting_width_limits] = conventional_turning_SLD_func(params, param_type, debug_plots)
    %Stability Lobe Generator for conventional turning operations
    %Based on methods described in Schmitz & Altintas Books
        %Takes structural system parameters, cutting force coefficient, and 
        %min/max spindle speeds & returns data for/creates a graph of the 
        %analytical stability lobes for a conventional turning scenario
        
    %Argument Handling for 3 different methods:
        arguments
            params struct
            param_type char {mustBeMember(param_type,{'m_c_k','wn_zeta_k','RAW_FRF'})} = 'm_c_k';
            debug_plots logical = false;
        end
    

    %Writing this on my own, with a slightly different method than Mert, to
    %test if I understand the analysis method.
    
    %Will turn this into a function, that can be called with system parameters
    
    %First, define/Import System parameters
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Determine system parameters depending on what we're given.

    switch param_type
        case 'm_c_k'
            %Starting from time domain parameters
            m_work = params.m_work; %(Kg)
            c_work = params.c_work; % (N/m/s)
            k_work = params.k_work; %(N/m)
    
            %Then solve for natural freq and damping ratio
            w_n = sqrt(k_work/m_work); %(rad/s)
            zeta = c_work/(2*sqrt(k_work*m_work)); %Unitless
        
        case 'wn_zeta_k'
            %We have everything we need directly
            w_n  = params.w_n;
            zeta = params.zeta;
            k_work = params.k_work;
        
        case 'RAW_FRF'
            %TODO: Add support for raw frequency response?

    end
    
    
    %Cutting force coefficient(s):
    k_f = params.k_f;
    
    %Range of Spindle Speeds we are interested in:
    min_spindle_speed = params.min_spindle_speed; %(rad/s)
    max_spindle_speed = params.max_spindle_speed; %(rad/s)
    spindle_speed_step_size = 0.01; %(rad/s), resolution
    spindle_speeds = min_spindle_speed:spindle_speed_step_size:max_spindle_speed; %(rad/s), output x axis
    
    %Using these, write an anon function for the system structural transfer 
    %function:
    %Probably a cleaner way to do this with control systems toolbox but whatever
    %This is Phi in Altintas
    work_displacement_feed_force_tf = @(s) (w_n^2)./(k_work*(s.^2 + 2*zeta*w_n.*s + w_n^2));
    %TODO? Generalize to multiple directional modes?

    %Second, generate a list of chatter frequencies to evaluate the system 
    %transfer function at
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %We can ignore chatter frequencies below the natural frequency since they
    %will be overlapped by another lobe.
    %Our upper bound can just be an arbitrary-ish high number, since we don't
    %know exactly where the lobes overlap.
    chatter_freq_step = 0.01; %Resolution in Rad/s
    chatter_freq_range = 500*2*pi; %500hz, pretty excessive
    chatter_freqs = w_n+chatter_freq_step:chatter_freq_step:(w_n+chatter_freq_range);
    
    %Get the Frequency response (FRF) of the transfer function by passing in 
    %this frequency range:
    work_displacement_force_frf = work_displacement_feed_force_tf(1i*chatter_freqs);
    
    
    %Third, for each chatter frequency, get the limting depth of cut
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %This is equation 3.3.1 in Schmitz and 4.13 in Altintas
    cutting_width_lim = -1./(2*k_f*real(work_displacement_force_frf));
    

    %Fourth, for each chatter frequency, get the remaining wave component
    %This is defined as epsilon; the non-integer part of the chatter imprints
    %left on the workpiece
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    epsilon = 2*pi - 2*atan2(real(work_displacement_force_frf),imag(work_displacement_force_frf));
    

    %Fifth, Iterate over each lobe, getting the spindle speeds:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    lobe_cutting_widths = []; %Save the lobes y axis to a large array, where each row is a lobe.
    %Iterate until we've found a lobe that is smaller than our minimum desired
    %speed. This is extremely conservative but ensures we find the full range
    prev_max = max_spindle_speed; 
    lobe_number = 0;
    while (prev_max > min_spindle_speed)
        
        %Fundamental thing here is that all the lobes are the same chatter 
        %frequencies and DoC limits, just stretched, shifted, and intersecting 
        %at different points.
        
        %Equation 3.3.2 in Schmitz, equivalent to 4.12 in Altintas, Calculates
        %the Spindle speed range for a lobe
        lobe_spindle_speeds = 1./(lobe_number + epsilon./(2*pi)) .* chatter_freqs;
    
        %Using the found spindle speeds, interpolate the cutting widths on a
        %standardized range of speeds.
        %Extrapolated points are set to infinity so they don't affect min values.
        interp_cutting_widths = interp1(lobe_spindle_speeds,cutting_width_lim,spindle_speeds,"linear",Inf);
    
        %Save the lobe spindle speeds to our array
        lobe_cutting_widths(:,lobe_number+1) = interp_cutting_widths;
    
        %Get the max and increment the counter for while loop purposes
        prev_max = max(lobe_spindle_speeds);
        lobe_number = lobe_number+1;
    
    end
    

    %Sixth, Find the lowest bounding lobe point for any giving frequency
    %(concatenating the lobes without finding the intersection points, which is
    %computationally expensive)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    concatenated_cutting_width_limits = zeros(size(spindle_speeds));
    
    %Iterate over the spindle speeds and save the minimum value of the lobes
    for idx = 1:length(spindle_speeds)
        concatenated_cutting_width_limits(idx) = min(lobe_cutting_widths(idx,:));
    end
    

    %Finally Return/Plot the Lobes:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if debug_plots
        %Plot the lobes:
        fig{1} = figure(501);
        clf(fig{1});
        plot(spindle_speeds*60/(2*pi),concatenated_cutting_width_limits*10^3);
        xlim([min_spindle_speed*60/(2*pi),max_spindle_speed*60/(2*pi)]);
        title("Conventional Turning Analytical SLD");
        xlabel("Spindle Speed (Rpm)");
        ylabel("Width of Cut (mm)");
    end

    % spindle_speeds and concatenated_cutting_width_limits are returned.
end