tic
clear all;
close all;
clc;

restoredefaultpath();
addpath('mshwfs');
addpath('lib');
addpath('quiver3D_pub') % Add 3d quiver plot function
select_colormaps;

%% Light Skyrmion parameters
p = 1;                  % polarity
m = 2;                  % vorticity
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
centerup= 1;
% White arrow === up
whiteup = 1;

% Skyrmion_light from AB
skyrmion_light_ab(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup)

% Quivers
S = skyrmion_rotation(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup,whiteup);
% % 3d Sphere with Quivers
% skyrmion_sphere(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerwhite,whiteup)

% %% Object Skyrmion parameters
% p = 3;                  % polarity
% m = 3;                  % vorticity
% gamma = 0;         % initial phase in pi radiance
% % g Angle of Rotation along x axis all in rad
% % b Angle of Rotation along y axis
% % a Angle of Rotation along z axis
% % order: 1 xyz 2 xzy 3 yxz 4 yzx 5 zxy 6 zyx
% g = 0;b = 0;a = 0;order = 1;
% [RotateAxis,RotateTheta] = RMatrix(g,b,a,order);
% % Object Skyrmion frin AB
% skyrmion2MM(p,m,gamma,RotateAxis,RotateTheta)

