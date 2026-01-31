function [chatter_detected, result] = thin_tube_td_sim_func(sim_params)
    %time_domain_sim_func: Simplified single SSV+MT simulation for 
    %chatter detection
    % - Takes a parameter struct as input, runs a time 
    % domain Thinwall tube turning simulation, and returns the results
    % as a struct

    %Sim Assumptions
    % - Z axis is in the direction of the spindle
    % - Tool is rigid and workpiece is flexible at the frequencies analyzed
    % - Assume feed direction (Lathe Z axis) deflection is insignificant
    % compared to radial deflection in the tube
    % - X variables are specified as radii.
    
    
    %% Unpack the data/simulation parameters:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %Spindle Speed and simulation length:
    w_spindle = sim_params.spindle.w_spindle; %rad/s, Spindle Speed
    num_rotations = sim_params.spindle.num_rotations; %int, number of revolutions in this sim
    
    %Discretization Parameters
    m_points = sim_params.discretization.m; %int, number of points per revolution
    disc_method = sim_params.discretization.method; % String, numerical method to use, either "FORWARD" or "SEMI-IMPLICIT"

    %Time parameters
    ts = (2*pi) / (m_points*w_spindle); %sec, Sampling time assuming const. number of points per revolution of spindle
    n_samples = num_rotations*m_points; %int
    time_length = ts*n_samples; %sec, total sim time
    time_series = 0:ts:time_length;

    %Sim debug parameters
    debug_plots = sim_params.debug.plots; %bool
        
    %Workpiece dynamic parameters:
    m_work = sim_params.work.M; %Kg, Square, Diagonal mass matrix
    c_work = sim_params.work.C; %N/m/s, Square, Diagonal Damping matrix
    k_work = sim_params.work.K; %N/m, Square, Diagonal Stiffness matrix

    %Get the Natural Frequency and Damping ratio from these:
    wn_work = (k_work / m_work) .^ (1/2); %Can do this elementwise since these are diagonal
    zeta_work = c_work / (2 * (m_work*k_work) .^ (1/2)); %zeta = c/2sqrt(mk)
    
    %Amplitude, phase, and lobe vectors to construct the mode shape from:
    A_ic = sim_params.work.A; %Unitless vec, Sinusoidal 'Weight' of each mode
    Theta_ic = sim_params.work.Theta; %rad/s vec, Relative sinusoidal phase of each mode
    i_c = sim_params.work.lobes; %int vec, Number of lobes each mode exhibits (eg. 2,3,4... waves around the circumference)
    n_modes = length(i_c);

    %Define the Normal Turning Parameters:
    dia = sim_params.turning.dia; %m, Passed through
    wallThickness = sim_params.turning.wallT; %m, Passed through
    cWidth = sim_params.turning.c_width; %m
    feedPerRev = sim_params.turning.feed_per_rev; %m
    
    %Define the tool parameters:
    %k_force = sim_params.turning.k_force; %N/m^2 Note: Force constants include geometric factors of tool/forces
    tool = sim_params.turning.tool;
    toolParams = sim_params.turning.tool.toolParams;
    model = sim_params.turning.model;

    %Define how we decide if a simulation results in chatter or not.
    chatter_threshold = sim_params.turning.chatter_thresh; %m, %TD Vibration threshold above which we call chatter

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
        U_ms(:,i) = A_ic(i) * cos(i_c(i) * theta_vec + Theta_ic(i));

    end
    
    
    %% Create Some Input Checking Plots
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if (debug_plots)
        
        %Initialize figure objects:
        figs = cell(1,1000); %Store figure handles here
        %tiles = cell(1,1000); %Store tiledlayout handles here
        
        %Plot the Workpiece Frequency Responses in modal space(Sanity Check):
        for i = 1:length(i_c)
            sys = tf(1,[m_work(i,i),c_work(i,i),k_work(i,i)]);
            figs{0+i} = figure(0+i);
            clf(figs{0+i});
            bode(sys);
        end

        %Plot the Mode shape:
        figs{10+1} = figure(10+1);
        clf(figs{10+1});

        %Create an array of uniform radius based on the part diameter
        r = 10^3 * (dia/2) * ones(length(theta_vec),1);
        polarplot(theta_vec,r,'k--','LineWidth',2,'DisplayName',"Initial Diameter"); %Plot the Normal radius
        hold on;

        for j = 1:n_modes
            %Superimpose the mode shape on the uniform radii
            mode_radii = r + U_ms(:,j);
        
            %Polar Plot each set of radii on the same figure
            polarplot(theta_vec,mode_radii,'LineWidth',2,'DisplayName',sprintf("%.2fhz Mode Shape",wn_work(j,j)/(2*pi)));
        end
        legend();
        title("Workpiece Mode Shapes");

    end
    
    %% Setup the time domain simulation:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %Distinction: 
    % x refers to the Lathe X axis position. It is the workpiece/tool radius.

    % Ym refers to the part deformation and deformation velocity in modal coordinates (Where the
    % modes are considered independently).

    % Qr refers to the relative deformation of the surface of the part
    % radially. 
    
    % q_cr refers to the relative defomration of the surface of the part from the tool, at the tool.
    % It is how much the workpiece is vibrating at the tool, and is what causes chatter.

    %Define the Discrete Dynamics and Control input matrices: A_d and B_d:
    I = eye(n_modes); %Appropriately sized Identity matrix

    switch disc_method
        case "SEMI-IMPLICIT"
            %This is our dynamics matrix (SEMI-IMPLICIT)
            A_d = [I - (ts^2) * (k_work / m_work), ts * I - (ts^2) * (c_work/m_work); ...
                   (-ts * k_work / m_work), I - (ts * c_work / m_work)];

            %This is our Control input matrix (SEMI-IMPLICIT)
            B_d = [(ts^2) * (I / m_work); ts * (I / m_work)];

        case "FORWARD"
            %This is our dynamics matrix (PURE FORWARD DIFFERENCING)
            A_d = [I, ts * I;...
                   (-ts * k_work / m_work), I - (ts * c_work / m_work)]; % See derivation document for details

            %This is our Control input matrix (PURE FORWARD DIFFERENCING)
            B_d = [zeros(n_modes) ; ts * (I / m_work)]; %See derivation document for details
        otherwise
            print("Epic Fail, select a sim method")
    end
  
    

    %Define an anon function to select the correct mode shape row, given an integration step: 
    U_row = @(k,U,U_len) U(mod(k-1,U_len)+1,:);

    %Define an anon function to get q_cr from Ym given angular position and
    %mode shape
    q_cr = @(U_row,Ym) (U_row * Ym(1:n_modes)); %Expects: (m/m row vec, m col vec), Returns (m scalar)

    %Define an anon function to get the dynamic cutting force Fcd from q_cr
    %Old
    %Fcd = @(Kf,w_c,f_pr,q_cr,q_crT) min(-Kf * w_c * (f_pr + q_cr - q_crT), 0); %Expects: (N/m^2, m, m, m, m), Returns: (N)
    if model == "PLUNGE"
        Fcd = @(w_c,f_pr,q_cr,q_crT) min(-toolParams.cuttingForceCoeffs * w_c * (f_pr + q_cr - q_crT), 0); %Expects: (m, m, m, m), Returns: (N)
    else
        Fcd = @(w_c,f_pr,q_cr,q_crT) [-1, 0, 0] * tool.calculateTurningForce(q_cr,q_crT,w_c,f_pr,false); %Expects: (m, m, m, m), Returns: (N) (Selection vector gets radial component)
    end
    
    %Define an anon function to transform Fcd into Modal coordinates
    Fcdm = @(U_row,Fcd) (U_row' * Fcd);

    %Define an anon function for doing euler integration in modal state
    %space
    Ym_new = @(A_d,B_d,Ym,Fcdm) ((A_d * Ym) + (B_d * Fcdm));

    %Compose these all into one super state space update function:
    Ym_ssu = @(k,Ym,YmT,U_row) Ym_new(A_d,B_d,Ym, Fcdm(U_row, Fcd(cWidth, feedPerRev, q_cr(U_row,Ym), q_cr(U_row,YmT))));

    %One last composition, Splitting this up so that I only call U_row()
    %once, although I'm not sure how significant this is...
    Ym_kp1 = @(k,Ym,YmT) Ym_ssu(k,Ym,YmT,U_row(k,U_ms,m_points));
    
    %Initialize the State array:
    Ym = zeros(2*n_modes,n_samples);

    %Ym(:,1+m_points) = [0.000001; 0];

    %Save the tool tip vibration for chatter detection purposes:
    q_cr_out = zeros(1,n_samples);

    %% Run the simulation:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for i = 1+m_points:n_samples
        
        Ym(:,i+1) = Ym_kp1(i,Ym(:,i),Ym(:,i-m_points));

        %Saving the tool tip output for chatter detection, this method is
        %kinda hacky since these anon functions end up getting called twice
        q_cr_out(i) = q_cr(U_row(i,U_ms,m_points),Ym(:,i));

       
    end
    
    %% Get the Chatter frequency of the resulting workpiece vibrations
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %Get the FFT Magnitude of the workpiece vibrations:
    plot_length = n_samples;
    fft_start = plot_length/2; %Only grab the second half of sim, more likely to be steady state
    n_samples_fft =  double(plot_length - fft_start);
    signal_fft = fft(q_cr_out(fft_start:plot_length).*10^3); %FFT of surface deviation in mm
    signal_amplitude = abs(signal_fft(1:floor(n_samples_fft/2+1))/n_samples_fft);
    signal_amplitude(2:end-1) = signal_amplitude(2:end-1) * 2; %Double everything except the DC & Nyquist frequencies for CC
    fft_bins = ((1/ts)/n_samples_fft) * (0:n_samples_fft/2); %bin width * array of bins
    
    %Get the max of the FFT Magnitudes to return
    %Excluded DC level and anything below 3rd harmonic of tool modulation, may need to update depending on system w_n
    [~,chatter_freq_idx] = max(signal_amplitude(fft_bins > sim_params.turning.min_chatter_freq));
    chatter_freq = fft_bins(chatter_freq_idx);

    %% Debug Plot the results:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Plot the time domain workpiece vibrations
    if(debug_plots)
        figs{20+1} = figure(20+1);
        clf(figs{20+1});
        plot(time_series(1:plot_length),q_cr_out(1:plot_length).*10^3) %plot in mm
        ylim([-0.2,0.2])
        %xlim([1,4.5])
        ylabel("Displacement (mm)")
        xlabel("Time (s)")
        title("Workpiece Vibration (u)")
        grid on;
        hold on;
        %plot(time_series(1:length(state_history)),state_history(2,:))
        
        %Plot the FFT of the workpiece vibration:
        figs{20+2} = figure(20+2);
        clf(figs{20+2});
        plot(fft_bins,signal_amplitude);
        ylabel("Displacement Amplitude (mm)");
        xlabel("Frequency (hz)");
        title("FFT of Workpiece Vibration (u)");
    end
    
    %% Determine if chatter is present or not:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Check if the magnitude in the last half of the simulation is greater than
    %the threshold.
    
    if (max(abs(q_cr_out(0.5*plot_length:plot_length))) < chatter_threshold)
        fprintf('\nChatter Free\n');
        chatter_detected = false;
    else
        fprintf('\nChatter Detected\n')
        chatter_detected = true;
    end

    %% Save things to the return structure:
    
    %Inputs:
    result.input.w_spindle = w_spindle;
    result.input.cWidth = cWidth;

    %Calculated params
    result.params.ts = ts;

    %Modal data
    result.modeShape.theta_vec = theta_vec;
    result.modeShape.U_ms = U_ms;
    
    %Simulation Outputs:
    result.output.time_series = time_series;
    result.output.Ym_state = Ym;
    result.output.q_cr = q_cr_out;
    result.output.chatter_detected = chatter_detected;
    result.output.plot_length = plot_length;

end


