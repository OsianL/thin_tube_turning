%Script which iterates over spindle speed and depth of cut using time
%domain simulations to generate a Stability Lobe diagram.

%Uses the psuedo_data_func.m
%uses time_domain_sim_func.m

tic;
%SLD Parameters/Dimensions:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Spindle Speed range
min_spindle_speed = (2*pi/60) * 800; %Rad/s
max_spindle_speed = (2*pi/60) * 1800; %Rad/s
spindle_speed_step_size = (2*pi/60) * 2.5; %Rad/s

%Cutting width range
min_cutting_width = 10^-3 * 0.5;%0.4;%1.25;%0.15; %m
max_cutting_width = 10^-3 * 4; %m
cutting_width_step_size = 10^-3 * 0.025; %m

%logical variable to plot the normalized version of the SLDs
plot_normalized = false;

%Run for a specific number of spindle revolutions rather than specific time
%to make chatter detection more consistent across diff spindle RPMs:
sim_rotations = 300; %200;

%Generate cutting width range
cutting_widths = min_cutting_width:cutting_width_step_size:max_cutting_width;
%Generate spindle speeds range
spindle_speeds = min_spindle_speed:spindle_speed_step_size:max_spindle_speed;

%Simulation parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Create a structure with most of the simulation parameters filled in.
%Note that spindle speed/depth of cut will be updated for each time domain
%simulation, but all other parameters will be reused.

%Debug params
sim_params.debug.plots = false;
sim_params.debug.return_vibration_data = false;

%time sim params
sim_params.time.length = sim_rotations/(min_spindle_speed/(2*pi)); %s

%Averaged 5800B4 params
w_n = 623.24 * 2*pi; %rad/s
zeta = 0.0116; %unitless
sim_params.work.k = 2.0893e+06; %N/m

%Bora Params
% sim_params.work.m = 0.0562;
% sim_params.work.k = 1.4542*10^7;
% zeta = 0.0273;
% w_n = sqrt(params.work.k/params.work.m);

%Mert MSEC Params
% w_n = 1570.8; %rad/s
% zeta = 0.02;%0.0273; %unitless
% sim_params.work.k = 1.46 * 10^7; %N/m

sim_params.work.m = sim_params.work.k /(w_n^2); %kg
sim_params.work.c = zeta*(2*sqrt(sim_params.work.m*sim_params.work.k)); %N/m/s

%Normal turning parmeters
sim_params.turning.dia_start = 10^-3 * 31.75; %m
sim_params.turning.c_width = min_cutting_width; %m, updated each iteration
sim_params.turning.feed_per_rev = 10^-3 * 0.04; %m
sim_params.turning.k_force = 245 * 10^6; %N/m^2 % Mert: 1338 * 10^6;
sim_params.turning.beta_force = 90 * (2*pi/360); %Rad, cutting force angle
sim_params.turning.alpha_dir = 0 * (2*pi/360); %Rad, sensitive direction
sim_params.turning.chatter_thresh = sim_params.turning.feed_per_rev * 0.4; %m vibration amplitude
sim_params.turning.sync_nominal_feed = true;

%SSVMT Parameters
sim_params.mt.modulation_amp = 1.05*sim_params.turning.feed_per_rev; %m
sim_params.mt.freq_ratio = 2.5; % Ratio of spindle and tool modulation frequencies
sim_params.mt.N = 10; %Number of spindle revolutions back to consider

%SSV & Spindle Data generation parameters:
spindle_params.data_length = sim_params.time.length + 1; %s, add a second as a buffer.
spindle_params.ts = 0.0001; %s, equivalent to 10khz, affects accuracy of chatter frequency
spindle_params.w_nominal = min_spindle_speed; %rad/s, updated iteratively
spindle_params.ssv_amplitude_ratio = 0.04; %Unitless, Ratio of SSV Amplitude to Nominal Spindle Speed (RVA)
spindle_params.ssv_freq_ratio = 0.05;%0.05; %(1)/(1000/60); %Unitless, Ratio of SSV Frequency to Spindle Freq (RVF)
spindle_params.use_noise = true; %logical, whether Sinusoidal noise is added to the spindle speed (present due to the spindle control loop)
spindle_params.ssv_type = 'Triangular';
spindle_params.ssv_param_type = 'Ratios';
spindle_params.debug_plots = sim_params.debug.plots; %Wether or not to display debug plots for spindle sped (probably doesn't do anything in parfor?)

%Conventional Stability Lobe Params:
conv_params.w_n = w_n;
conv_params.zeta = zeta;
conv_params.k_work = sim_params.work.k;
conv_params.k_f = sim_params.turning.k_force;
conv_params.max_spindle_speed = max_spindle_speed;
conv_params.min_spindle_speed = min_spindle_speed;

%Prep for the time domain simulations:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Prep the output arrays:
max_widths = zeros(size(spindle_speeds));
chatter_frequencies = zeros(size(spindle_speeds));
width_warning_flags = false(size(spindle_speeds));


%Run the time domain simulations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%iterate over the spindle speeds, use parfor so we can run multiple
%simulations in parallel
parfor i = 1:length(spindle_speeds)

    %Grab a fresh instance of the spindle & sim parameters
    updated_spindle_params = spindle_params;
    updated_sim_params = sim_params;

    %Grab the current Spindle Speed:
    updated_spindle_params.w_nominal = spindle_speeds(i);

    %Adjust sim time based on the spindle speed:
    updated_sim_params.time.length = sim_rotations/(updated_spindle_params.w_nominal/(2*pi));
    updated_spindle_params.data_length = updated_sim_params.time.length + 1;

    %Generate the Spindle Data for this spindle speed:
    spindle_data = psuedo_data_func(updated_spindle_params);

    %Iterate over depth of cut, going from low to high
    for j = 1:length(cutting_widths)

        %Update cutting width and run the simulation
        updated_sim_params.turning.c_width = cutting_widths(j);
        [chatter_detected, chatter_freq] = time_domain_sim_func(spindle_data,updated_sim_params);
    
        %Stop and record if/when we find an unstable depth of cut, save that
        %point.
        if chatter_detected
            max_widths(i) = updated_sim_params.turning.c_width;
            chatter_frequencies(i) = chatter_freq;
            %Also check if our min_cutting_width guess was bad.
            if (updated_sim_params.turning.c_width == min_cutting_width)
                width_warning_flags(i) = true;
            end
            break    
        end

        if ~chatter_detected && cutting_widths(j) == max_cutting_width
            max_widths(i) = cutting_widths(j);
            width_warning_flags(i) = true;

        end

    end

end


%Graph the Results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Get the Analytical conventional Stability lobes to compare against.
[conv_speeds,conv_c_widths] =  conventional_turning_SLD_func(conv_params,'wn_zeta_k',sim_params.debug.plots);

%Convert Units for Graphing
spindle_speeds_RPM = (60/(2*pi)) * spindle_speeds;
max_widths_mm = 10^3 * max_widths;
conv_speeds_rpm =  (60/(2*pi))* conv_speeds;
conv_widths_mm = 10^3 * conv_c_widths;

%Plot the points that we found iterating over spindle speeds:
f{1} = figure(301);
clf(f{1})
plot(conv_speeds_rpm,conv_widths_mm,'k-.','LineWidth',2);
hold on;
plot(spindle_speeds_RPM,max_widths_mm,'r','LineWidth',2);
ylim([0, max_cutting_width * 10^3])
ylabel(sprintf("Max Depth of Cut (mm, minimum %.2f)",min_cutting_width * 10^3));
xlabel("Spindle Speed (RPM)");
legend("Analytical Conventional Stability","Time Domain Stability");

%Add a title w/ information:
ssv_amp_str = num2str(spindle_params.ssv_amplitude_ratio);
ssv_per_str = num2str(spindle_params.ssv_freq_ratio);
mod_amp_string = num2str(sim_params.mt.modulation_amp);
freq_ratio_str = num2str(sim_params.mt.freq_ratio);
title({"Stability Lobe Diagram ", ...
        ['Wn: ', num2str(w_n,3), ', Zeta: ' ,num2str(zeta,3),', K: ',num2str(sim_params.work.k,3)], ...
        ['RVA: ', ssv_amp_str, ', RVF: ', ssv_per_str, ', Type: ',spindle_params.ssv_type], ...
        ['Modulation Amplitude: ', mod_amp_string, ', Frequency Ratio: ', freq_ratio_str]});

%TODO: Figure out how best to save data as a .mat and write a seperate fig
%script.
%Don't forget to apply the Export Profile
%Other Fancy Export settings
grid on; %Turn Grid and Box on
box on;
ax = gca; %Set the axis linewidth higher so its visible
ax.LineWidth = 1.5;

if plot_normalized
    %Normalize Units for Graphing
    spindle_speeds_normalized = spindle_speeds/w_n;
    mean_specific_cutting_force_coef = (sim_params.turning.k_force*max_widths)/(sim_params.work.m*w_n^2);
    conv_spindle_speeds_normalized = conv_speeds/w_n;
    conv_mean_specific_cutting_force_coef = (sim_params.turning.k_force*conv_c_widths)/(sim_params.work.m*w_n^2);

    %Plot the normalized points
    f{2} = figure(302);
    clf(f{2});
    plot(conv_spindle_speeds_normalized,conv_mean_specific_cutting_force_coef,'k--','LineWidth',2);
    hold on;
    plot(spindle_speeds_normalized,mean_specific_cutting_force_coef,'r','LineWidth',2);
    ylim([0, (sim_params.turning.k_force*max_cutting_width)/(sim_params.work.m*w_n^2)+.1])
    %xlim([0.1,0.2])
    ylabel("Max Specific Cutting Force Coef (k_1 or H_0/w_n^2)");
    xlabel("Normalized Spindle Speed (w_s/w_n)");
    legend("Analytical Conventional Stability","Time Domain Stability");
    
    %Add a title w/ information:
    title({"Stability Lobe Diagram ", ...
            ['Wn: ', num2str(w_n,3), ', Zeta: ' ,num2str(zeta,3),', K: ',num2str(sim_params.work.k,3)], ...
            ['RVA: ', ssv_amp_str, ', RVF: ', ssv_per_str, ', Type: ',spindle_params.ssv_type], ...
            ['Modulation Amplitude: ', mod_amp_string, ', Frequency Ratio: ', freq_ratio_str]});

    %TODO: Figure out how best to save data as a .mat and write a seperate fig
    %script.
    %Don't forget to apply the Export Profile
    %Other Fancy Export settings
    grid on; %Turn Grid and Box on
    box on;
    ax = gca; %Set the axis linewidth higher so its visible
    ax.LineWidth = 1.5;

end


%Do Some output checking in case we messed something up...
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Check the flag to see if our guess was bad, just in case:
if any(width_warning_flags == true)
    if max(max_widths) == max_cutting_width
        fprintf('WARNING! Max cutting width too low!\nStable WoC may be greater than %.2f at certain speeds\n',max_cutting_width);
    end
    if min(max_widths) == min_cutting_width
        fprintf('WARNING! Min cutting width too large!\nStable WoC may be lower than %.2f at certain speeds\n',min_cutting_width);
    end
else
    %Guess was good, let us know the margin we had so we can choose a better guess if we have to run again:
    initial_guess_margin = (min(max_widths) - (cutting_width_step_size + min_cutting_width))*10^3;
    max_guess_margin = (max_cutting_width - (max(max_widths) + cutting_width_step_size))*10^3;
    fprintf('Initial and Max WoC guess was acceptable.\nMinimum margin of initial width is: %.2fmm.\nMinimum margin of max width is: %.2fmm.\n', initial_guess_margin,max_guess_margin);    
end

toc;
