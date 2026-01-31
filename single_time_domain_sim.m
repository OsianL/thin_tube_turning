%Script which iterates over spindle speed and depth of cut using time
%domain simulations to generate a Stability Lobe diagram.

%Uses the psuedo_data_func.m
%uses time_domain_sim_func.m

clc; clear all; % close all;
tic;

%% Simulation parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Create a structure with most of the simulation parameters filled in.
%Note that spindle speed/depth of cut will be updated for each time domain
%simulation, but all other parameters will be reused.

%Temporary variable used to choose which simulation method to use:
% fixed = "tool";
fixed = "tube";

%Spindle Speed and simulation length:
sim_params.spindle.w_spindle = 1000 * (2*pi/60); %rad/s, Spindle Speed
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
sim_params.turning.tool = tool; %TODO: Update this to get a struct defining the tool.

%Normal turning parmeters
sim_params.turning.dia = 10^-3 * 70; %m
sim_params.turning.wallT = 10^-3 * 1; %m
sim_params.turning.c_width = 0.15 * 10^-3; %m
sim_params.turning.feed_per_rev = 10^-3 * 0.04; %m
%sim_params.turning.k_force = 245 * 10^6; %N/m^2 % Mert: 1338 * 10^6; %Unused currently, replaced by tool.toolParams.cuttingForceCoeffs
sim_params.turning.chatter_thresh = sim_params.turning.feed_per_rev * 0.4; %m vibration amplitude
sim_params.turning.min_chatter_freq = 100 * 2*pi; %Frequencies which are exlcuded in chatter detection.


%Conventional Stability Lobe Params:
% conv_params.w_n = w_n;
% conv_params.zeta = zeta;
% conv_params.k_work = sim_params.work.k;
% conv_params.k_f = sim_params.turning.k_force;
% conv_params.max_spindle_speed = max_spindle_speed;
% conv_params.min_spindle_speed = min_spindle_speed;

%% Run the time domain simulation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Assumes the mode shape is fixed to the tube
if fixed == "tube"
    [chatter_detected, result] = thin_tube_td_sim_func(sim_params);
end

%Assumes the mode shape is fixed to the tool
if fixed == "tool"
    [chatter_detected, result] = thin_tube_fixed_ms_td_sim_func(sim_params);
end

%% Graph the Results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%For the Fixed tube sim, we can easily subplot multiple points around the
%tube:

%Get the dimensions of the mode shape
ms_length = height(result.modeShape.U_ms);
ms_width = width(result.modeShape.U_ms);

%Define a set of angles we want to measure the modal displacements at
degree_incs = [-100; -80; -60; -40; -20; 0; 20; 40; 60];
idx_incs = round(ms_length * (mod(360+degree_incs,360) / 360));

if fixed == "tube"
    %Our function for selecting the correct row of the Mode Shape.
    U_row = @(k,U,U_len) U(mod(k-1,U_len)+1,:);
    
    %Define an output matrix
    q_out = zeros(length(degree_incs),length(result.output.q_cr));
    
    %Iterate over the desired angles
    for i = 1:length(idx_incs)
        
        %Select the starting MS angle.
        idx = idx_incs(i) - 1;
    
        %Iterate over the output modal displacements
        for j = 1:length(result.output.Ym_state)
    
            %Select the MS row
            ms_row = U_row(idx+j, result.modeShape.U_ms,ms_length);
            
            %Save the output
            q_out(i,j) = ms_row * result.output.Ym_state(1:ms_width,j);
    
        end
    end
end

if fixed == "tool"
    q_out = result.output.q_cr;
end

%We do some plotting:
plot_length = result.output.plot_length;

f = figure(200);
t = tiledlayout(9,1);
axeslist = [];

%Iterate and Plot all the Rows:
for i = 1:height(q_out)
    axeslist(i) = nexttile(t);
    plot(result.output.time_series(1:plot_length),q_out(i,1:plot_length) * 10^3);
    title(sprintf("%d Degrees off tool",degree_incs(i)));
    ylabel("Disp (mm)");
end

title(t,"Surface Vibration")
xlabel("Time (s)");
linkaxes(axeslist);

toc;
