%Script which iterates over spindle speed and depth of cut using time
%domain simulations to generate a Stability Lobe diagram.

%Uses the psuedo_data_func.m
%uses time_domain_sim_func.m

%clc; clear all; % close all;
tic;

%% Simulation parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Create a structure with most of the simulation parameters filled in.
%Note that spindle speed/depth of cut will be updated for each time domain
%simulation, but all other parameters will be reused.

%Temporary variable used to choose which simulation method to use:
% fixed = "tool";
fixed = "tube";

%Initial Spindle Speed and simulation length:

spindle_speeds = (2*pi/60) * (1000 : 10 : 1800);
cut_depths = (10^-3) * (0.15 : 0.01 : 0.8);

sim_params.spindle.w_spindle = spindle_speeds(1); %rad/s, Spindle Speed

sim_params.spindle.num_rotations = 30; %int, number of revolutions in this sim
sim_params.discretization.m = 6000; %int, number of points per revolution
sim_params.discretization.method = "SEMI-IMPLICIT";

%Debug params
sim_params.debug.plots = false;

%Modal params - Modal Analysis V5
% sim_params.work.M = [0.117055, 0, 0;...
%                      0, 0.034814, 0;...
%                      0, 0, 0.067651]; %Kg

% sim_params.work.K = [44352151.5, 0, 0;...
%                      0, 24256680.8, 0;...
%                      0, 0, 59727491.5;]; %N/m

% zeta = [0.008069, 0, 0;...
%         0, 0.000595, 0;...
%         0, 0, 0.000317]; %Unitless

%Params from Modulated Turning Proj.
sim_params.work.M = [0.1362];
sim_params.work.K = [2089300];

zeta = [0.0116];
w_n = (sim_params.work.K / sim_params.work.M) .^ (1/2);


% %Params from Nakano et al:
% zeta = 0.093 * 0.01; %Listed as Percent
% 
% sim_params.work.K = [1 /( 2 * zeta * ((1.8 * 10^-5) / (1943 * 2*pi)))]; %N/m, estimated from Fig 3a. 
% sim_params.work.M = [sim_params.work.K / ((1943 * 2*pi)^2)]; %Kg, Estimated from K and Table 1.

sim_params.work.C = zeta * ( 2 * (sim_params.work.M * sim_params.work.K) .^ (1/2)); %zeta = c/2sqrt(mk)

%Amplitude, phase, and lobe vectors to construct the mode shape from:
sim_params.work.A = [1];%[3.847, 5.222, 4.475]; %Unitless vec, Sinusoidal 'Weight' of each mode IS THIS MASS NORMALIZED?? SHOULD IT BE MASS NORMALIZED OR NOT?
sim_params.work.Theta = [0];%[0, 0, 0]; %rad/s vec, Relative sinusoidal phase of each mode
sim_params.work.lobes = [3];%[2, 3, 4]; %int vec, Number of lobes each mode exhibits (eg. 2,3,4... waves around the circumference)

%Tool and cutting method:
toolParams.leadAngle = -10 * (2*pi/360); %rad
toolParams.reliefAngle = 20 * (2*pi/360); %rad
toolParams.noseRadius = 0.8 * 10^-3; %m
toolParams.maxDepth = 5 * 10^-3; %m
toolParams.discretizationStep = 0.0001 * 10^-3; %m
toolParams.rakeAngle = 10 * (2*pi/360);
toolParams.cuttingForceCoeffs = [0, 0, 250 * 10^6;...     %As described in Eqn 4-2 in Eynian Mahdi 2010 Thesis (Pg 48)
                                 0, 0, 250 * 10^6;...
                                 0, 0, 250 * 10^6;];
sim_params.turning.model = "OD"; % Cutting force model to use: "PLUNGE", or "OD" currently supported

% toolParams.cuttingForceCoeffs = 250 *10^6;
% sim_params.turning.model = "PLUNGE";

tool = TurningTool(toolParams);
sim_params.turning.tool = tool; 

%Normal turning parmeters
sim_params.turning.dia = 10^-3 * 70; %m
sim_params.turning.wallT = 10^-3 * 1; %m
sim_params.turning.c_width = cut_depths(1); %m
sim_params.turning.feed_per_rev = 10^-3 * 0.04; %m
sim_params.turning.k_force = toolParams.cuttingForceCoeffs; %N/m^2 % Mert: 1338 * 10^6; %Unused currently, replaced by tool.toolParams.cuttingForceCoeffs
sim_params.turning.chatter_thresh = sim_params.turning.feed_per_rev * 0.4; %m vibration amplitude
sim_params.turning.min_chatter_freq = 100 * 2*pi; %Frequencies which are exlcuded in chatter detection.

%TODO: Update this method to handle multiple modes, different forms of
%k_force, etc
%Conventional Stability Lobe Params:
conv_params.m_work = sim_params.work.M;
conv_params.c_work = sim_params.work.C;
conv_params.k_work = sim_params.work.K;
conv_params.k_f = max(sim_params.turning.k_force,[],"all"); %Temporarily wrapping this in a max() to handle the matrix form
conv_params.max_spindle_speed = max(spindle_speeds);
conv_params.min_spindle_speed = min(spindle_speeds);

%% Run the time domain simulation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
max_depths = zeros(size(spindle_speeds));
width_warning_flags = zeros(size(spindle_speeds));

parfor i = 1:length(spindle_speeds)

    for j = 1:length(cut_depths)

        %Create a copy of the sim parameters and update speed/cut depth/etc
        updated_sim_params = sim_params;
        updated_sim_params.turning.w_spindle = spindle_speeds(i);
        updated_sim_params.turning.c_width = cut_depths(j);
    
        %Assumes the mode shape is fixed to the tube
        if fixed == "tube"
            [chatter_detected, result] = thin_tube_td_sim_func(updated_sim_params);
        end
        
        %Assumes the mode shape is fixed to the tool
        if fixed == "tool"
            [chatter_detected, result] = thin_tube_fixed_ms_td_sim_func(updated_sim_params);
        end
    
        %Stop iterating in the vertical axis once we find chatter:
        if chatter_detected
            max_depths(i) = cut_depths(j);
            
            %Also check if our min_cutting_width guess was bad.
            if (updated_sim_params.turning.c_width == min(cut_depths))
                width_warning_flags(i) = true;
            end
            break;
        end

        %If we never reach the maximum depth, set a flag for that too:
        if ~chatter_detected && cut_depths(j) == max(cut_depths)
            max_depths(i) = cut_depths(j);
            width_warning_flags(i) = true;
        end

    end

end

%% Graph the Results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Get the Analytical conventional Stability lobes to compare against.
[conv_speeds,conv_c_depths] =  conventional_turning_SLD_func(conv_params,'m_c_k',sim_params.debug.plots);

%Convert Units for Graphing
spindle_speeds_RPM = (60/(2*pi)) * spindle_speeds;
max_depths_mm = 10^3 * max_depths;
conv_speeds_rpm =  (60/(2*pi))* conv_speeds;
conv_depths_mm = 10^3 * conv_c_depths;

%Plot the points that we found iterating over spindle speeds:
f{1} = figure(301);
clf(f{1})
plot(conv_speeds_rpm,conv_depths_mm,'k-.','LineWidth',2);
hold on;
plot(spindle_speeds_RPM,max_depths_mm,'r','LineWidth',2);
ylim([0, max(cut_depths) * 10^3])
ylabel(sprintf("Max Depth of Cut (mm, minimum %.2f)", min(cut_depths) * 10^3));
xlabel("Spindle Speed (RPM)");
legend("Analytical Conventional Stability","Time Domain Stability");

%Add a title w/ information:
title({"Stability Lobe Diagram ", ...
        ['Wn: ', num2str(w_n,3), ', Zeta: ' ,num2str(zeta,3),', K: ',num2str(sim_params.work.K,3)]});

%TODO: Figure out how best to save data as a .mat and write a seperate fig

%Check the flag to see if our guess was bad, just in case:
if any(width_warning_flags == true)
    if max(max_depths) == max(cut_depths)
        fprintf('WARNING! Max cutting width too low!\nStable WoC may be greater than %.2f at certain speeds\n',max(cut_depths));
    end
    if min(max_depths) == min(cut_depths)
        fprintf('WARNING! Min cutting width too large!\nStable WoC may be lower than %.2f at certain speeds\n',min(cut_depths));
    end
else
    %Guess was good, let us know the margin we had so we can choose a better guess if we have to run again:
    initial_guess_margin = (min(max_depths) - (mean(diff(cut_depths)) + min(cut_depths)))*10^3;
    max_guess_margin = (max(cut_depths) - (max(max_depths) + mean(diff(cut_depths))))*10^3;
    fprintf('Initial and Max WoC guess was acceptable.\nMinimum margin of initial width is: %.2fmm.\nMinimum margin of max width is: %.2fmm.\n', initial_guess_margin,max_guess_margin);    
end

toc;
