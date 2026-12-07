tic
clear all;
close all;
clc;

restoredefaultpath();
addpath('mshwfs');
addpath('lib');
addpath('quiver3D_pub') % Add 3d quiver plot function
select_colormaps;

%% Skyrmion parameters
p = 1;                  % polarity
m = 2;                  % vorticity
gamma = 0;         % initial phase
RotateAxis = [1,0,0];   % Rotation Axis (dont need to normalise)
RotateTheta = 0;     % Rotation Angle (anticlockwisely)


skyrmion_rotation(p,m,gamma,RotateAxis,RotateTheta);

skyrmion2MM(p,m,gamma,RotateAxis,RotateTheta)

toc


