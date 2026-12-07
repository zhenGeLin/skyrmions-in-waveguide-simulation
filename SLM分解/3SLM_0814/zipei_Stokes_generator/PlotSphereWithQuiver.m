figure()
nsurf = 144;        % Must be even to find the equator
nlat = sqrt(nsurf);      % number of points on latitude
nlong = sqrt(nsurf);     % number of points on longitude
viewangle = [0 0];

nedges = 20;
n = [nsurf,nedges];
xlimit = [-1.5 1.5];
ylimit = [-1.5 1.5];
zlimit = [-1.5 1.5];

np = 1;     % an abitary position on north pole, between 1 to nsurf+1
sp = 1;     % an abitary position on south pole, between 1 to nsurf+1
% nlat = 12;      % number of points on latitude
% nlong = 12;     % number of points on longitude

addpath('quiver3D_pub')
addpath('lib')
select_colormaps;
upsidedown = 1;


% for i = 1:1 % change to i = 1:2 to plot longitudinal and latitudinal lines
i = 1;
I = 1;

chivec = linspace(-pi/2,pi/2,n(i)+1);
psivec = linspace(-pi,pi,n(i)+1);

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
if i == 1
%     mainfig = figure(1);
    % plot the sphere
%     axes;
    subplot(1,1,1)
    surf(s1,s2,s3,col,'Facealpha',0.7,'EdgeColor','none');
    axis equal
    axis off
    xlim(xlimit)
    ylim(ylimit)
    zlim(zlimit)

    %     tempfig = figure(11);
    % plot the quivers
    %     ax2 = axes;
    hold on
    % Put quivers on the poles
%     axes;
%     subplot(1,1,1)
    putquiver(S(1,sp,:)*1.15,S(1,sp,:)*1.15,squeeze(col(1,sp,:))'); % south pole
    putquiver(S(nsurf+1,np,:)*1.15,S(nsurf+1,np,:)*1.15,squeeze(col(nsurf+1,np,:))'); % north pole
    % Put quivers on other positions

    for ilat = 1:nlat
        for ilong = 1:nlong
            putquiver(S(ilat*nlat+1,ilong*nlong+1,:)*1.15,S(ilat*nlat+1,ilong*nlong+1,:)*1.15,squeeze(col(ilat*nlat+1,ilong*nlong+1,:))');
        end
    end
    axis equal
    axis off
    material dull
%     % add light 
    
%    lightangle(viewangle(1),viewangle(2))
% %    lightangle(0,90)
% %    lightangle(viewangle(1)+90,viewangle(2))
% %    lightangle(120,30)
%    lightangle(viewangle(1)+180,viewangle(2))
% %    lightangle(240,30)
% % lightangle(viewangle(1)+270,viewangle(2))
% %    lightangle(300,30)
% %    lightangle(0,-90)
% %    lighting Phong 



    xlim(xlimit)
    ylim(ylimit)
    zlim(zlimit)    
    view(viewangle)
    %     h = light;
    %     c = h.Color;
    %     h.Style = 'infinite';
    %     lighting flat

    %     % Prepare and set matching limits
    %     xl = [ax1.XLim ; ax2.XLim] ;
    %     xl = [min(xl(:,1)) , max(xl(:,2))] ;
    %     yl = [ax1.YLim ; ax2.YLim] ;
    %     yl = [min(yl(:,1)) , max(yl(:,2))] ;
    %     zl = [ax1.ZLim ; ax2.ZLim] ;
    %     zl = [min(zl(:,1)) , max(zl(:,2))] ;
    %
    %     hax = [ax1;ax2] ;
    %     set(hax,'XLim',xl,'YLim',yl,'ZLim',zl)
    %     % Remove secondary axes background, then move it to main figure
    %     ax2.Visible = 'off' ;
    %     ax2.Parent = mainfig ;
    %     delete(tempfig)
    %     % Adjust the view to be sure
    %     ax2.View = ax1.View ;
end
%     if i == 2
%         figure(1)
%         hold on
%         surf(s1,s2,s3,col,'FaceColor','none','EdgeColor','interp','Edgealpha',0.7);
%         hold off
%     end

% end

% figure(1)
% % Adjust the view to be sure
% ax2.View = ax1.View ;

% % h = light;
% % c = h.Color;
% % h.Style = 'infinite';
% lighting flat


nplate = 500;
I = 1;

x = linspace(-1,1,nplate+1);

[X,Y] = meshgrid(x,x);
[theta,radius] = cart2pol(X,Y);
theta(radius>1) = nan;
radius(radius>1) = nan;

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

SS = [
    transpose(s1(:));
    transpose(s2(:));
    transpose(s3(:));
    ];
SS = reshape(SS',nplate+1,nplate+1,3);
col = zeros(nplate+1,nplate+1,3);
for j = 1:nplate+1
    for k = 1:nplate+1
        col(j,k,:) = get_col(SS(j,k,:));
    end
end

SS = [reshape(s1,1,[]); reshape(s2,1,[]); reshape(s3,1,[])];
% S = S./kron(s0', ones(3, 1));
p = sqrt(sum(SS.^2));
N = nplate + 1;
dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
rr = sqrt(xx.^2 + yy.^2) <1;
stokes = SS./p;
%     stokes(:, ~rr) = nan;
tmp = stokes(:, rr);

%     figure(7)
%     h1 = axes;
%     plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
%         'abscolmap', ellipses.abscolmap, ...
%         'undersamp', 17, ...
%         'scale', ellipses.scale, ...
%         'back', [1,1,1], ...
%         'linewidth', ellipses.linewidth, ...
%         'cmap', cm.ellip, 'fill', 1, ...
%         'hsv', 1, ...
%         'quiver', 1, ...
%         'stemratio',0.3,...     % Stem length:Arrow length
%         'stemwidth', 5, ...     % width of arrow
%         'stemlength',2.5,...      % length of arrow
%         'zoffset', 0.25,...
%         'drawplate',1,...       % Draw a plate
%         'platepixels',1000000,...  % Number of pixels in a plate default 9662
%         'pixelsize',20,...      % Size of each pixel
%         'transparency',0.3,...       % Plate transpanrency
%         'drawellipse',0,...     % Remove ellipse
%         'circularsamp',6,...    % circular sampling, inner circle sample, undersamp is no longer working
%         'camlight',5);          % Number of light sources
%     view(30,30);
%
%
function [col_] = get_col(S_)
h_ = (atan2(S_(2), S_(1))/pi + 1)/2;
s_ = 1 - (S_(3) > 0).*(abs(S_(3)).^(3/2));
v_ = 1 - (S_(3) < 0).*(abs(S_(3)).^(3/2));
col_ = hsv2rgb([h_, s_, v_]);
end

%
