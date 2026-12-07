 %% Sphere with Ellipse
nsurf = 100;        % Must be even to find the equator
nlat = sqrt(nsurf);      % number of points on latitude
nlong = sqrt(nsurf);     % number of points on longitude

nedges = 20;
n = [nsurf,nedges];
viewangle = [30 0];
viewangle2d = [viewangle(1) 30];

np = 1;     % an abitary position on north pole, between 1 to nsurf+1
sp = 1;     % an abitary position on south pole, between 1 to nsurf+1

halfplate = 0 ; % W.I.P.
addpath('quiver3D_pub')
addpath('lib')
select_colormaps;
upsidedown = 1;


% for i = 1:1 % change to i = 1:2 to plot longitudinal and latitudinal lines
i = 1;
I = 1;

    chivec = linspace(-pi/2,pi/2,n(i)+1);
    psivec = linspace(-pi/2+viewangle(1)/180*pi,pi/2+viewangle(1)/180*pi,n(i)+1);

[twopsi,twochi] = meshgrid(psivec,chivec);
p = ones(size(twopsi));

% if upsidedown~=0
%     chi = -chi;
% end


s0 = I;
s1 = I.*p.*cos(twopsi).*cos(twochi);
s2 = I.*p.*sin(twopsi).*cos(twochi);
s3 = I.*p.*sin(twochi);

S = [
    transpose(s1(:));
    transpose(s2(:));
    transpose(s3(:));
    ];
S = reshape(S',n(i)+1,n(i)+1,3);
col = zeros(n(i)+1,n(i)+1,3);
for j = 1:n(i)+1
    for k = 1:n(i)+1
        col(j,k,:) = get_col(S(j,k,:));
    end
end
        if upsidedown~=0
            col = flip(col,1);
        end
% if i == 1
    mainfig = figure(3);
    % plot the sphere
%     ax1 = axes;
    surf(s1,s2,s3,col,'Facealpha',0.7,'EdgeColor','none');
%     axis equal
%     view([35 30])
%     axis off
    
%     tempfig = figure(11);
    % plot the quivers
%     ax2 = axes;
    hold on
    % Put quivers on the poles
    putellipse(S(1,sp,:),squeeze(col(1,sp,:))'); % south pole
    putellipse(S(nsurf+1,np,:),squeeze(col(nsurf+1,np,:))'); % north pole
    
    
        % Put ellipses on other positions
    for ilat = 1:nlat-1
        for ilong = 1:nlong
            putellipse(S(ilat*nlat+1,ilong*nlong+1,:),squeeze(col(ilat*nlat+1,ilong*nlong+1,:))');
        end
    end
 %% Sphere with Quiver   
        chivec = linspace(-pi/2,pi/2,n(i)+1);
    psivec = linspace(pi/2+viewangle(1)/180*pi,3*pi/2+viewangle(1)/180*pi,n(i)+1);

[twopsi,twochi] = meshgrid(psivec,chivec);
p = ones(size(twopsi));

% if upsidedown~=0
%     chi = -chi;
% end


s0 = I;
s1 = I.*p.*cos(twopsi).*cos(twochi);
s2 = I.*p.*sin(twopsi).*cos(twochi);
s3 = I.*p.*sin(twochi);

S = [
    transpose(s1(:));
    transpose(s2(:));
    transpose(s3(:));
    ];
S = reshape(S',n(i)+1,n(i)+1,3);
col = zeros(n(i)+1,n(i)+1,3);
for j = 1:n(i)+1
    for k = 1:n(i)+1
        col(j,k,:) = get_col(S(j,k,:));
    end
end
        if upsidedown~=0
            col = flip(col,1);
        end
% if i == 1
    figure(3);
    % plot the sphere
%     ax1 = axes;
    surf(s1,s2,s3,col,'Facealpha',0.7,'EdgeColor','none');
    

%     
%     
%     
    putquiver(S(1,sp,:),squeeze(col(1,sp,:))'); % south pole
    putquiver(S(nsurf+1,np,:),squeeze(col(nsurf+1,np,:))'); % north pole
    for ilat = 1:nlat-1
        for ilong = 1:nlong
            putquiver(S(ilat*nlat+1,ilong*nlong+1,:),squeeze(col(ilat*nlat+1,ilong*nlong+1,:))');
        end
    end
   
    view(viewangle)
    axis equal
    axis off
    material dull
    camlight('headlight')
%% 2d quiver
nplate = 500;
I = 1;

    x = linspace(-1,1,nplate+1);

    [X,Y] = meshgrid(x,x);
    [theta,radius] = cart2pol(X,Y);
    theta(radius>1) = nan;
    radius(radius>1) = nan;
    
    if halfplate == 1
    theta(theta>(-pi/2+0.1)+viewangle(1)/180*pi & theta<=0) = nan; 
    theta(theta<(pi/2-0.1)+viewangle(1)/180*pi & theta>=0) = nan;
    end
    
    twopsi = theta;
    if upsidedown ==0
    twochi = radius*pi-pi/2;
    else
        twochi = pi/2-radius*pi;
    end
    % radius 0 to 1 chi -pi/2 to pi/2
    % radius 0 to 1 chi pi/2 to -pi/2
    
    p = ones(size(twopsi));
    
    
    s0 = I;
    s1 = I.*p.*cos(twopsi).*cos(twochi);
    s2 = I.*p.*sin(twopsi).*cos(twochi);
    s3 = I.*p.*sin(twochi);
    
%     for i = 1:size(X,1)
%         for j = 1:size(Y,1)
%             s1_temp = s1(i,j);
%             
%         end
%     end
    
    S = [
        transpose(s1(:));
        transpose(s2(:));
        transpose(s3(:));
        ];
    S = reshape(S',nplate+1,nplate+1,3);
    col = zeros(nplate+1,nplate+1,3);
    for j = 1:nplate+1
        for k = 1:nplate+1
            col(j,k,:) = get_col(S(j,k,:));
        end
    end

    S = [reshape(s1,1,[]); reshape(s2,1,[]); reshape(s3,1,[])];
    % S = S./kron(s0', ones(3, 1));
    p = sqrt(sum(S.^2));
    N = nplate + 1;
    dd = linspace(-1, 1, N);
    [xx, yy] = meshgrid(dd, dd);
    rr = sqrt(xx.^2 + yy.^2) <1;
    stokes = S./p;
%     stokes(:, ~rr) = nan;
    tmp = stokes(:, rr);
    
    figure(7)
    h1 = axes;
    plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
        'abscolmap', ellipses.abscolmap, ...
        'undersamp', 17, ...
        'scale', ellipses.scale, ...
        'back', [1,1,1], ...
        'linewidth', ellipses.linewidth, ...
        'cmap', cm.ellip, 'fill', 1, ...
        'hsv', 1, ...
        'quiver', 1, ...
        'stemratio',0.3,...     % Stem length:Arrow length
        'stemwidth', 5, ...     % width of arrow
        'stemlength',2.5,...      % length of arrow
        'zoffset', 0.25,...
        'drawplate',1,...       % Draw a plate
        'platepixels',1000000,...  % Number of pixels in a plate default 9662
        'pixelsize',20,...      % Size of each pixel
        'transparency',0.3,...       % Plate transpanrency
        'drawellipse',0,...     % Remove ellipse
        'circularsamp',6,...    % circular sampling, inner circle sample, undersamp is no longer working
        'camlight',5);          % Number of light sources
    view(viewangle2d);
    
    
%% 2d Ellipse
nplate = 500;
I = 1;

x = linspace(-1,1,nplate+1);

[X,Y] = meshgrid(x,x);
[theta,radius] = cart2pol(X,Y);
theta(radius>1) = nan;
radius(radius>1) = nan;
if halfplate == 1
theta(theta<(-pi/2-0.1)+viewangle(1)/180*pi) = nan; 
theta(theta>(pi/2+0.1)+viewangle(1)/180*pi) = nan;
end 
twopsi = theta;
if upsidedown ==0
    twochi = radius*pi-pi/2;
else
    twochi = pi/2-radius*pi;
end
% radius 0 to 1 chi -pi/2 to pi/2
% radius 0 to 1 chi pi/2 to -pi/2

p = ones(size(twopsi));


s0 = I;
s1 = I.*p.*cos(twopsi).*cos(twochi);
s2 = I.*p.*sin(twopsi).*cos(twochi);
s3 = I.*p.*sin(twochi);

for i = 1:size(X,1)
    for j = 1:size(Y,1)
        s1_temp = s1(i,j);
        
    end
end

S = [
    transpose(s1(:));
    transpose(s2(:));
    transpose(s3(:));
    ];
S = reshape(S',nplate+1,nplate+1,3);
col = zeros(nplate+1,nplate+1,3);
for j = 1:nplate+1
    for k = 1:nplate+1
        col(j,k,:) = get_col(S(j,k,:));
    end
end

S = [reshape(s1,1,[]); reshape(s2,1,[]); reshape(s3,1,[])];
% S = S./kron(s0', ones(3, 1));
p = sqrt(sum(S.^2));
N = nplate + 1;
dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
rr = sqrt(xx.^2 + yy.^2) <= 1;
stokes = S./p;
stokes(:, ~rr) = nan;
tmp = stokes(:, rr);

figure(8)
h1 = axes;
plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
    'abscolmap', ellipses.abscolmap, ...
    'undersamp', 17, ...
    'scale', ellipses.scale, ...
    'back', [1,1,1], ...
    'linewidth', ellipses.linewidth, ...
    'cmap', cm.ellip, ...
    'fill', 1, ...
    'hsv', 1, ...
    'quiver', 0, ...
    'stemratio',0.3,...     % Stem length:Arrow length
    'stemwidth', 5, ...     % width of arrow
    'stemlength',2.5,...      % length of arrow
    'zoffset', 0.25,...
    'drawplate',0,...       % Draw a plate
    'platepixels',500000,...  % Number of pixels in a plate default 9662
    'pixelsize',20,...      % Size of each pixel
    'transparency',0.3,...       % Plate transpanrency
    'drawellipse',1,...     % Remove ellipse
    'circularsamp',6,...     % Circular sampling
    'camlight',5);          % Number of light sources
view(viewangle2d);

figure(8)
axis off
% figure(8)
% axis off
% figure(8)
% axis off

%% Functions    
function [col_] = get_col(S_)
h_ = (atan2(S_(2), S_(1))/pi + 1)/2;
s_ = 1 - (S_(3) > 0).*(abs(S_(3)).^(3/2));
v_ = 1 - (S_(3) < 0).*(abs(S_(3)).^(3/2));
col_ = hsv2rgb([h_, s_, v_]);
end