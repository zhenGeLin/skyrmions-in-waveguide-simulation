% Plot a skyrmion based on given parameters
% p                 % polarity
% m                 % vorticity
% gamma         % initial phase
% RotateAxis    % Rotation Axis (dont need to normalise)
% RotateTheta      % Rotation Angle (anticlockwisely)
% S             % stokes output
function S = skyrmion_rotation(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup,whiteup)
%% Plot Parameters
R = 1;          % maximum radius
numarrow = 6;   % number of quivers
whiteup = whiteup;    % While arrow pointing up
viewangle = [0 60];
xlimit = [-1.5 1.5];
ylimit = [-1.5 1.5];
zlimit = [-0.25 0.25];
Beta_Angle = Beta_Angle; % 设置沿着半径方向，球order的增加，往圆心方向加为0，往圆外方向增加设置为1
% （note:当设置往圆心加的时候，中心是蓝色开始，往圆外加的时候，中心点是红色）
%% 对中心点进行反转（可选择1或者-1），默认1
centerup=centerup;

%% Plot
figure()
% Rotation Matrix
u = RotateAxis/sqrt(sum(RotateAxis.^2));      % A unit vector
RotationMatrix = [cos(RotateTheta)+u(1)^2*(1-cos(RotateTheta)) u(1)*u(2)*(1-cos(RotateTheta))-u(3)*sin(RotateTheta) u(1)*u(3)*(1-cos(RotateTheta))+u(2)*sin(RotateTheta);...
    u(2)*u(1)*(1-cos(RotateTheta))+u(3)*sin(RotateTheta) cos(RotateTheta)+u(2)^2*(1-cos(RotateTheta)) u(2)*u(3)*(1-cos(RotateTheta))-u(1)*sin(RotateTheta);...
    u(3)*u(1)*(1-cos(RotateTheta))-u(2)*sin(RotateTheta) u(3)*u(2)*(1-cos(RotateTheta))+u(1)*sin(RotateTheta) cos(RotateTheta)+u(3)^2*(1-cos(RotateTheta))];

% Set number of quivers
rvec = linspace(0,1,numarrow+1);
%         rvec = cat(2,linspace(-1,0,numarrow),linspace(0,1,numarrow));
tvec = linspace(-pi,pi,numarrow^2+1);
[phi,r] = meshgrid(tvec,rvec);
% Calculate number of arrows in each circle
for itvec = 2:numarrow+1
    t_temp = linspace(-pi,pi,numarrow*(itvec-1)+1);
    phi(itvec,1:numarrow*(itvec-1)+1) = t_temp;
    phi(itvec,numarrow*(itvec-1)+2:length(phi)) = 0;
end


%% Plot plate
axes;
hold on
N = 401;    %  number of surfaces
dd = linspace(-1, 1, N);
[xq, yq] = meshgrid(dd, dd);
[phiq,rq] = cart2pol(xq,yq);
rr = sqrt(xq.^2 + yq.^2) <= 1;


xq_ = zeros(size(rq,1),size(rq,2));
yq_ = zeros(size(rq,1),size(rq,2));
zq_ = zeros(size(rq,1),size(rq,2));
rgbq_ = zeros(size(rq,1),size(rq,2),3);
mx_ = zeros(size(rq,1),size(rq,2));
my_ = zeros(size(rq,1),size(rq,2));
mz_ = zeros(size(rq,1),size(rq,2));
for i = 1:size(rq,1)
    for j = 1:size(rq,2)
        x = rq(i,j)*cos(phiq(i,j));y = rq(i,j)*sin(phiq(i,j));z = 0; % Plane coordinates
        xq_(i,j) = x; yq_(i,j) = y; zq_(i,j) = z;
        if Beta_Angle == 0
            theta = pi-pi*rq(i,j)/R;    % Angle of the skyrmion centre
        else
            theta = pi*rq(i,j)/R;
        end
        %         theta = pi-theta;
        matrix = RotationMatrix*[cos(m*phiq(i,j)+gamma)*sin(p*theta);...
            sin(m*phiq(i,j)+gamma)*sin(p*theta);...
            centerup*cos(p*theta)];
        mx = matrix(1);my = matrix(2);mz = matrix(3);
        mx_(i,j) = mx; my_(i,j) = my; mz_(i,j) = mz;

%         if whiteup == 1
            hue1 = (atan2(my,mx)/pi+1)/2;
            hue1 = hue1+0.5;
            hue1(hue1>1) = hue1-1;
            hue2 = 1-10^-15-(mz>0)*(abs(mz)^(3/2)); % So that white is 'greyer'
            hue3 = 1-(mz<0)*(abs(mz)^(3/2));
%         else
%             hue1 = (atan2(my,mx)/pi+1)/2;
%             hue1 = hue1+0.5;
%             hue1(hue1>1) = hue1-1;
%             hue2 = 1-10^-15-(mz<0)*(abs(mz)^(3/2));
%             hue3 = 1-(mz>0)*(abs(mz)^(3/2));
%         end
        rgb = squeeze(hsv2rgb(hue1,hue2,hue3))';
        rgbq_(i,j,:) = rgb;
    end
end

% assignin('base','rgbq_',rgbq_)

xq_(~rr) = nan;
yq_(~rr) = nan;
zq_(~rr) = nan;
rgbq_ = rgbq_*0.8+0.2;      % Make black background not that black

surf(xq_,yq_,zq_-0.125,rgbq_,'EdgeColor','none','FaceColor','interp');
hold off

axis equal;
axis off
view(viewangle)
xlim(xlimit)
ylim(ylimit)
zlim(zlimit)
% assignin('base','mx_',mx_)
S = [mx_(:)'; my_(:)'; mz_(:)'];
Skyrmion_number = skyrm_numb(S);
title(num2str(Skyrmion_number))

%% Plot Arrows
x_ = zeros(size(r,1),size(r,2));
y_ = zeros(size(r,1),size(r,2));
z_ = zeros(size(r,1),size(r,2));
% x_(~rr) = nan;
% y_(~rr) = nan;
% z_(~rr) = nan;
rgb_ = zeros(size(r,1),size(r,2),3);
%
mx_ = zeros(size(r,1),size(r,2));
my_ = zeros(size(r,1),size(r,2));
mz_ = zeros(size(r,1),size(r,2));
hold on
axes;
for i = 1:size(r,1)
    for j = 1:size(r,2)
        x = r(i,j)*cos(phi(i,j));y = r(i,j)*sin(phi(i,j));z = 0; % Plane coordinates
        x_(i,j) = x; y_(i,j) = y; z_(i,j) = z;
        if Beta_Angle == 0
            theta = pi-pi*r(i,j)/R;    % Angle of the skyrmion centre
        else
            theta = pi*r(i,j)/R;
        end
        %         theta = pi-theta;
        matrix = RotationMatrix*[cos(m*phi(i,j)+gamma)*sin(p*theta);...
            sin(m*phi(i,j)+gamma)*sin(p*theta);...
            centerup*cos(p*theta)];
        mx = matrix(1);my = matrix(2);mz = matrix(3);
        mx_(i,j) = mx; my_(i,j) = my; mz_(i,j) = mz;

%         if whiteup == 1
            hue1 = (atan2(my,mx)/pi+1)/2;
            hue1 = hue1+0.5;
            hue1(hue1>1) = hue1-1;
            hue2 = 1-10^-15-(mz>0)*(abs(mz)^(3/2)); % -10^-15 so that white is 'greyer'
            hue3 = 1-(mz<0)*(abs(mz)^(3/2));
%         else
%             hue1 = (atan2(my,mx)/pi+1)/2;
%             hue1 = hue1+0.5;
%             hue1(hue1>1) = hue1-1;
%             hue2 = 1-10^-15-(mz<0)*(abs(mz)^(3/2));
%             hue3 = 1-(mz>0)*(abs(mz)^(3/2));
%         end
        rgb = squeeze(hsv2rgb(hue1,hue2,hue3))';
        rgb_(i,j,:) = rgb;
        posArray = [x,y,z];
        if whiteup == 1
            magnitudeArray = [mx,my,mz];       % a negative sign added here so that white - up - centre
        else
            magnitudeArray = [mx,my,-mz];
        end
        quiver3D(posArray,magnitudeArray,rgb,0.3,0.25,0.125);
    end
end
hold off
camlight('headlight')
camlight('headlight')
camlight('headlight')
% camlight('headlight')
lighting phong
material dull
axis equal;
axis off
view(viewangle)
xlim(xlimit)
ylim(ylimit)
zlim(zlimit)
set(gcf,'color','w');

%% Plot stokes ellipse
figure()
stokes_(1,:) = mx_(:)';
stokes_(2,:) = my_(:)';
stokes_(3,:) = mz_(:)';
[psi_, chi_] = stokes2psichi(stokes_);   % psi and chi of stokes sphere
chi_ = reshape(chi_,size(r,1),size(r,2));
psi_ = reshape(-psi_,size(r,1),size(r,2));
for ii = 1:size(chi_,1)
    for jj = 1:size(chi_,2)
        chi = chi_(ii,jj);
        psi = psi_(ii,jj);
        
        xpolar = cos(chi);
        ypolar = sin(chi);
        zpolar = 0;
        n=64;
        [X,Y,Z] = ellipsoid(0,0,0,xpolar,ypolar,zpolar,n);  % Create a single ellipsoid
        
        % Rotate the ellipsoid
        R = [cos(psi) -sin(psi) 0;
            sin(psi) cos(psi) 0;
            0 0 1];
        coord = [X(:) Y(:) Z(:)];
        coord_rotated = coord*R;
        X = reshape(coord_rotated(:,1),n+1,n+1);
        Y = reshape(coord_rotated(:,2),n+1,n+1);
        Z = reshape(coord_rotated(:,3),n+1,n+1);
        hold on
        colmatrix = zeros(size(X,1),size(X,2),3);
        for iii = 1:size(X,1)
            for jjj = 1:size(X,2)
                colmatrix(iii,jjj,:) = rgb_(ii,jj,:);
            end
        end
        x = x_(ii,jj); y = y_(ii,jj); 
        surf(X*0.08+x,Y*0.08+y,Z,colmatrix,'EdgeColor','interp');
    end
end

title(num2str(Skyrmion_number))
axis equal;
axis off
view(viewangle)
xlim(xlimit)
ylim(ylimit)
zlim(zlimit)

figure()
select_colormaps;
N = sqrt(numel(S)/3);

dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
                h1 = subplot(1, 2, 1);
                plot_stokes_ellipses(h1, S, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 32, ...
                    'scale', ellipses.scale, ...
                    'back', ellipses.back, ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, 'fill', 1, ...
                    'hsv', 0, ...
                    'quiver', 1, ...
                    'scalebyz', 10, ...
                    'zoffset', 1);
                view(-20, 10);
                h1 = subplot(1, 2, 2);
                plot_stokes_ellipses(h1, S, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 32, ...
                    'scale', ellipses.scale, ...
                    'back', ellipses.back, ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, 'fill', 1, ...
                    'hsv', 1, ...
                    'quiver', 1, ...
                    'scalebyz',10, ...
                    'zoffset', 1);
                view(-20, 10);


end
