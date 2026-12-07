tic
clear all;
% close all;
clc;

restoredefaultpath();
addpath('mshwfs');
addpath('lib');
addpath('quiver3D_pub') % Add 3d quiver plot function
select_colormaps;

%% Light Skyrmion parameters
p = 1;                  % polarity
m = 1;                  % vorticity
gamma = 0;         % initial phase in pi radiance
% g Angle of Rotation along x axis all in rad
% b Angle of Rotation along y axis
% a Angle of Rotation along z axis
% order: 1 xyz 2 xzy 3 yxz 4 yzx 5 zxy 6 zyx 
g = 0;b = 0;a = 0;order = 1;
[RotateAxis,RotateTheta] = RMatrix(g,b,a,order);
% RotateAxis = [0,0,0];   % Rotation Axis (dont need to normalise)
% RotateTheta = 0;     % Rotation Angle (anticlockwisely)

% 设置沿着半径方向，球order的增加，往圆心方向加为0，往圆外方向增加设置为1
Beta_Angle=0;
% 对中心点进行反转（可选择1或者-1），默认1
centerup = -1;
% White arrow === up
whiteup = 1;

% number of pixels on SLM, Please select an odd number!
Nslm = 301; % number of pixels of SLM is Nslm*Nslm (101?)
%Nslm = 101; % number of pixels of SLM is Nslm*Nslm (101?)

% Radius of the inner bag. Only valid for order 2 skyrmion bags
R_inner = 0.5;

% order of the outer skyrmion, must be an Integer, 
% higher order = thinner ring, lower order = thicker ring.
ringorder = 1;

% Further adjust the Width of the Ring (based on radius = 1/(ringorder*2))
Ringwidth_outer = 0.5;

% Further adjust the Width of the Ring (based on radius = 1/(ringorder*2))
Ringwidth_inner = 0.5;

% number of bags [innerlayer outerlayer], set numbags(2) = 0 for single
% layer
numbags = [15,4];

% Plot and get Stokes
[Stokes,stokes_cell] = skyrmionBags(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup,whiteup,Nslm,ringorder,numbags,Ringwidth_outer,Ringwidth_inner,R_inner);
save("Bags_Stokes.mat","Stokes");
toc