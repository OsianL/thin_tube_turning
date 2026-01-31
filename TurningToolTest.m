%Generate a ~DNMG-like insert and plot it:
clc; clear all; close all;

%Input struct:
toolParams.leadAngle = 10 * (2*pi/360); %rad
toolParams.reliefAngle = 20 * (2*pi/360); %rad
toolParams.noseRadius = 0.8 * 10^-3; %m
toolParams.maxDepth = 5 * 10^-3; %m
toolParams.discretizationStep = 0.001 * 10^-3; %m
toolParams.rakeAngle = 10 * (2*pi/360);
toolParams.cuttingForceCoeffs = [0, 0, 250 * 10^6;...     %As described in Eqn 4-2 in Eynian Mahdi 2010 Thesis (Pg 48)
                                 0, 0, 250 * 10^6;...
                                 0, 0, 250 * 10^6;];

%Turning Tool
tool = TurningTool(toolParams);

%Plotting the turning tool
f{1} = figure(1);
clf(f{1})
plot(tool.toolControlCenter(:,2),tool.toolControlCenter(:,1));
hold on;
plot(tool.toolControlCenter(:,3),tool.toolControlCenter(:,1));
axis("equal")

%Test calculating the cutting force/plotting the chip zone:
u_t = 0.06 * 10^-3;
u_tau = 0.01 *10^-3;
d_nom = 2*10^-3;
fpr = 0.2 * 10^-3;
debug_plot = true;

force = tool.calculateTurningForce(u_t,u_tau,d_nom,fpr,debug_plot);
