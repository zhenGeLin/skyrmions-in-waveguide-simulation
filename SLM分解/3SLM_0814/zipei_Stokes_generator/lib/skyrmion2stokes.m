% Generate stokes(3,:) from skyrmion parameters
function stokes = skyrmion2stokes(p,m,gamma,RotateAxis,RotateTheta)
%% Plot Parameters
figure()
R = 1;          % maximum radius
numarrow = 6;   % number of quivers
whiteup = 0;    % While arrow pointing up
viewangle = [0 60];
xlimit = [-1.5 1.5];
ylimit = [-1.5 1.5];
zlimit = [-0.25 0.25];

% Rotation Matrix
u = RotateAxis/sqrt(sum(RotateAxis.^2));      % A unit vector
RotationMatrix = [cos(RotateTheta)+u(1)^2*(1-cos(RotateTheta)) u(1)*u(2)*(1-cos(RotateTheta))-u(3)*sin(RotateTheta) u(1)*u(3)*(1-cos(RotateTheta))+u(2)*sin(RotateTheta);...
    u(2)*u(1)*(1-cos(RotateTheta))+u(3)*sin(RotateTheta) cos(RotateTheta)+u(2)^2*(1-cos(RotateTheta)) u(2)*u(3)*(1-cos(RotateTheta))-u(1)*sin(RotateTheta);...
    u(3)*u(1)*(1-cos(RotateTheta))-u(2)*sin(RotateTheta) u(3)*u(2)*(1-cos(RotateTheta))+u(1)*sin(RotateTheta) cos(RotateTheta)+u(3)^2*(1-cos(RotateTheta))];

% Set number of quivers
rvec = linspace(0,1,numarrow+1);
tvec = linspace(-pi,pi,numarrow^2+1);
[phi,r] = meshgrid(tvec,rvec);
% Calculate number of arrows in each circle
for itvec = 2:numarrow+1
    t_temp = linspace(-pi,pi,numarrow*(itvec-1)+1);
    phi(itvec,1:numarrow*(itvec-1)+1) = t_temp;
    phi(itvec,numarrow*(itvec-1)+2:length(phi)) = 0;
end

x_ = zeros(size(r,1),size(r,2));
y_ = zeros(size(r,1),size(r,2));
z_ = zeros(size(r,1),size(r,2));
rgb_ = zeros(size(r,1),size(r,2),3);

%
s1_ = zeros(size(r,1),size(r,2));
s2_ = zeros(size(r,1),size(r,2));
s3_ = zeros(size(r,1),size(r,2));

%
mx_ = zeros(size(r,1),size(r,2));
my_ = zeros(size(r,1),size(r,2));
mz_ = zeros(size(r,1),size(r,2));

for i = 1:size(r,1)
    for j = 1:size(r,2)
        x = r(i,j)*cos(phi(i,j));y = r(i,j)*sin(phi(i,j));z = 0; % Plane coordinates
        x_(i,j) = x; y_(i,j) = y; z_(i,j) = z;
        theta = pi-pi*r(i,j)/R;    % Angle of the skyrmion centre
%         theta = pi-theta;
        % Matrix indicating the skyrmion vectors
        matrix = RotationMatrix*[cos(m*phi(i,j)+gamma)*sin(p*theta);...
            sin(m*phi(i,j)+gamma)*sin(p*theta);...
            cos(p*theta)];
        mx = matrix(1);my = matrix(2);mz = matrix(3);
        mx_(i,j) = mx; my_(i,j) = my; mz_(i,j) = mz;
        
        % Get Stokes vectors from the skyrmion vectors
        s1_(i,j) = mx;
        s2_(i,j) = my;
        s3_(i,j) = mz;       
        
        if whiteup == 1
            hue1 = (atan2(my,mx)/pi+1)/2;
            hue1 = hue1+0.5;
            hue1(hue1>1) = hue1-1;
            hue2 = 1-10^-15-(mz>0)*(abs(mz)^(3/2)); % So that white is 'greyer'
            hue3 = 1-(mz<0)*(abs(mz)^(3/2));
        else
            hue1 = (atan2(my,mx)/pi+1)/2;
            hue1 = hue1+0.5;
            hue1(hue1>1) = hue1-1;
            hue2 = 1-(mz<0)*(abs(mz)^(3/2));
            hue3 = 1-(mz>0)*(abs(mz)^(3/2));
        end
        rgb = squeeze(hsv2rgb(hue1,hue2,hue3))';
        rgb_(i,j,:) = rgb;
    end
end

% assignin('base','x_',x_)
% assignin('base','y_',y_)
% assignin('base','z_',z_)


stokes_(1,:) = s1_(:)';
stokes_(2,:) = s2_(:)';
stokes_(3,:) = s3_(:)';

stokes = stokes_;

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


axis equal;
axis off
view(viewangle)
xlim(xlimit)
ylim(ylimit)
zlim(zlimit)

end