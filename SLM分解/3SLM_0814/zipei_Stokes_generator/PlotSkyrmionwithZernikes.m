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
% p                  % polarity
% m                  % vorticity
% gamma       % initial phase
% RotateAxis    % Rotation Axis (dont need to normalise)
% RotateTheta      % Rotation Angle (anticlockwisely)
%% From Zernike to Skyrmion
nz_max = 1;     % maximun n-order of zernike

for nz = 0:nz_max
    for mz = -nz:2:nz
        % m
        m = abs(mz);
        if m ==0
            m = 1;
        end
        % p
        p = (nz + abs(mz))/2+1 - m; % Since p+m and nz+mz are topologically equivalent
        % axis and theta
        if nz == 0 && mz == 0
            RotateAxis = [1 0 0];
            RotateTheta = pi;            
        elseif mz == 0
            RotateAxis = [0 0 1];       % Arbritary
            RotateTheta = 0;
        elseif mz <0
            RotateAxis = [1 0 0];
            RotateTheta = pi/2;
        else
            RotateAxis = [0 1 0];
            RotateTheta = -pi/2;
        end
        % gamma
        gamma = 0;  % 0 for Neel, pi/2 for Bloch, m<0 for Anti
        
        skyrmion_light(p,m,gamma,RotateAxis,RotateTheta);
        title(['Z_{' int2str(nz) '}^{' int2str(mz) '}, p = {' int2str(p) '} m = {' int2str(m) '} \gamma = {' int2str(gamma) '}'])

        

        stokes_input = [1,0,0,1];
        skyrmion2MM(p,m,gamma,RotateAxis,RotateTheta)
        title(['Z_{' int2str(nz) '}^{' int2str(mz) '}, p = {' int2str(p) '} m = {' int2str(m) '} \gamma = {' int2str(gamma) '}'])
        
        
        toc

    end
end









