function [Stokes2,stokes_cell] = skyrmionLattice(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup,whiteup,dlattice,XYlim,Nslm)
u = RotateAxis/sqrt(sum(RotateAxis.^2));      % A unit vector
RotationMatrix = [cos(RotateTheta)+u(1)^2*(1-cos(RotateTheta)) u(1)*u(2)*(1-cos(RotateTheta))-u(3)*sin(RotateTheta) u(1)*u(3)*(1-cos(RotateTheta))+u(2)*sin(RotateTheta);...
    u(2)*u(1)*(1-cos(RotateTheta))+u(3)*sin(RotateTheta) cos(RotateTheta)+u(2)^2*(1-cos(RotateTheta)) u(2)*u(3)*(1-cos(RotateTheta))-u(1)*sin(RotateTheta);...
    u(3)*u(1)*(1-cos(RotateTheta))-u(2)*sin(RotateTheta) u(3)*u(2)*(1-cos(RotateTheta))+u(1)*sin(RotateTheta) cos(RotateTheta)+u(3)^2*(1-cos(RotateTheta))];

Nslm = Nslm; % number of pixels of SLM is Nslm*Nslm
R = 1;   % radius of one skymion
viewangle = [0 90];
XYlimit = XYlim*R;
xlimit = [-XYlimit XYlimit];
ylimit = [-XYlimit XYlimit];
zlimit = [-0.25*R 0.25*R];

%% Calculate position of each skyrmion
d_lattice = dlattice*R;
h1_max = ceil(xlimit(2)/d_lattice)+1;
h1_min = floor(xlimit(1)/d_lattice)-1;
h2_max = ceil(ylimit(2)/d_lattice/sind(60))+1;
h2_min = floor(ylimit(1)/d_lattice/sind(60))-1;

h1 = h1_min:1:h1_max; % horizontal right
h2 = h2_min:1:h2_max; % up right

xcent = zeros(1,length(h1)*length(h2));
ycent = zeros(1,length(h1)*length(h2));
count = 0;
for i = 1:length(h1)
    for j = 1:length(h2)
        count = count+1;
        xcent(count) = h1(i)*d_lattice+h2(j)*cosd(60)*d_lattice;
        ycent(count) = h2(j)*sind(60)*d_lattice;
    end
end
xcent_temp = xcent;
ycent_temp = ycent;
xcent_temp(xcent-R>xlimit(2)|xcent+R<xlimit(1)|ycent-R>ylimit(2)|ycent+R<ylimit(1)) = nan;
ycent_temp(xcent-R>xlimit(2)|ycent-R>ylimit(2)|xcent+R<xlimit(1)|ycent+R<ylimit(1)) = nan;
xcent(isnan(xcent_temp)|isnan(ycent_temp)) = [];
ycent(isnan(xcent_temp)|isnan(ycent_temp)) = [];
figure(456)
plot(xcent,ycent,'*')

%% Work out Stokes sampling across the whole region

N = ceil(Nslm/XYlim);    %  number of surfaces in each skyrmion
dd = linspace(-R, R, N);
[xq, yq] = meshgrid(dd, dd);
[phiq,rq] = cart2pol(xq,yq);
rr = sqrt(xq.^2 + yq.^2) <= 1.01;
xq_ = zeros(size(rq,1),size(rq,2));
yq_ = zeros(size(rq,1),size(rq,2));
zq_ = zeros(size(rq,1),size(rq,2));
rgbq_ = zeros(size(rq,1),size(rq,2),3);
mx_ = zeros(size(rq,1),size(rq,2));
my_ = zeros(size(rq,1),size(rq,2));
mz_ = zeros(size(rq,1),size(rq,2));
col_ = zeros(size(rq,1),size(rq,2),3);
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


        hue1 = (atan2(my,mx)/pi+1)/2;
        hue1 = hue1+0.5;
        hue1(hue1>1) = hue1-1;
        hue2 = 1-10^-15-(mz>0)*(abs(mz)^(3/2)); % So that white is 'greyer'
        hue3 = 1-(mz<0)*(abs(mz)^(3/2));

        rgb = squeeze(hsv2rgb(hue1,hue2,hue3))';
        rgbq_(i,j,:) = rgb;

        S3_ = mz;
        cmap = jet(256);
        Ncols = size(cmap, 1);
        colind_ = round(Ncols*(S3_ + 1)/2);

        colind_ = max([1, colind_]);
        colind_ = min([Ncols, colind_]);
        heights = cmap;
        col_(i,j,:) = heights(colind_, :);

    end
end


% get skyrmion (~nan) part
xq_(~rr) = nan;
yq_(~rr) = nan;
zq_(~rr) = nan;
xq_skyr = xq_;
yq_skyr = yq_;
zq_skyr = zq_;


% Store all the parameters as N_skyr*N_skyr*numskyrmion
xq_lattice = zeros(size(xq_,1),size(xq_,2),length(xcent));
yq_lattice = zeros(size(yq_,1),size(yq_,2),length(xcent));
zq_lattice = zeros(size(zq_,1),size(zq_,2),length(xcent));
mx_lattice = zeros(size(rq,1),size(rq,2),length(xcent));
my_lattice = zeros(size(rq,1),size(rq,2),length(xcent));
mz_lattice = zeros(size(rq,1),size(rq,2),length(xcent));
S_lattice = zeros(3,size(rq,1)*size(rq,2),length(xcent));
for index = 1:length(xcent)
    xq_temp = xq_skyr+xcent(index);
    yq_temp = yq_skyr+ycent(index);
    zq_temp = zq_skyr;
    limit = xq_temp>xlimit(1)&xq_temp<xlimit(2)&yq_temp>ylimit(1)&yq_temp<ylimit(2);
    xq_temp(~limit) = nan;
    yq_temp(~limit) = nan;
    zq_temp(~limit) = nan;
    xq_lattice(:,:,index) = xq_temp;
    yq_lattice(:,:,index) = yq_temp;
    zq_lattice(:,:,index) = zq_temp;
    mx_temp = mx_;
    my_temp = my_;
    mz_temp = mz_;
    mx_temp(~limit) = nan;
    my_temp(~limit) = nan;
    mz_temp(~limit) = nan;
    mx_lattice(:,:,index) = mx_temp;
    my_lattice(:,:,index) = my_temp;
    mz_lattice(:,:,index) = mz_temp;

    S = [mx_temp(:)'; my_temp(:)'; mz_temp(:)'];

    S_lattice(:,:,index) = S;

end


Stokes = zeros(3,Nslm*Nslm);
stokes_cell = cell(Nslm,Nslm);
Xslm = linspace(xlimit(1),xlimit(2),Nslm);
Yslm = linspace(xlimit(1),xlimit(2),Nslm);
[xslm, yslm] = meshgrid(Xslm, Yslm);
xq_lattice_temp = reshape(xq_lattice,1,size(xq_lattice,1)*size(xq_lattice,2)*size(xq_lattice,3));
yq_lattice_temp = reshape(yq_lattice,1,size(yq_lattice,1)*size(yq_lattice,2)*size(yq_lattice,3));
xslm = reshape(xslm,1,size(xslm,1)*size(xslm,2));
yslm = reshape(yslm,1,size(yslm,1)*size(yslm,2));
S_lattice_temp = reshape(S_lattice,size(S_lattice,1),size(S_lattice,2)*size(S_lattice,3));
index = zeros(1,length(xslm));
for islm = 1:length(xslm)
    [~,index(islm)] = min(abs(xslm(islm)-xq_lattice_temp)+abs(yslm(islm)-yq_lattice_temp));
    Stokes(:,islm) = S_lattice_temp(:,index(islm));
end

% Calculate skyrmion number of Skyrmion lattice
lattice = 1;
[Skyrmion_number,Ns2] = skyrm_numb(Stokes,lattice);
Ns2 = -Ns2;
Skyrmion_number = -Skyrmion_number;

% Stokes as 3*Nslm*Nslm matrix
Stokes2 = reshape(Stokes,3,sqrt(size(Stokes,2)*size(Stokes,3)),sqrt(size(Stokes,2)*size(Stokes,3)));
% Stokes as Nslm*Nslm{4,1}cell
for iislm = 1:size(stokes_cell,1)
    for jjslm = 1:size(stokes_cell,2)
        stokes_cell{iislm,jjslm} = [1;Stokes2(:,Nslm,Nslm)];
    end
end



figure(1)
subplot(2,4,4)
imagesc([xlimit(1) xlimit(2)],[ylimit(1) ylimit(2)],Ns2)
axis equal
xlim(xlimit)
ylim(ylimit)
title(['Skyrmion Density',num2str(sum(Skyrmion_number))])
colormap jet
axis off


%% Sampling Quivers and Stokes

Stokes = reshape(Stokes,3,size(Stokes,2)*size(Stokes,3));
N = sqrt(size(Stokes,2));

dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
select_colormaps;

%% Plate Only
figure(1)
h = subplot(2,4,1);
axis off
plot_stokes_ellipses_3dquiver_lattice(h, Stokes, xx, yy, ...
    'abscolmap', ellipses.abscolmap, ...
    'undersamp', ellipses.sampling, ...
    'scale', ellipses.scale, ...
    'back', [1,1,1], ...
    'linewidth', ellipses.linewidth, ...
    'cmap', cm.ellip, 'fill', 1, ...
    'hsv', 1, ...
    'quiver', 0, ...
    'stemratio',0.3,...     % Stem length:Arrow length
    'stemwidth', 5, ...     % width of arrow
    'stemlength',2.5,...      % length of arrow
    'zoffset', 0.25,...     % Whenever plot a plate there should be a z offset to remove black points
    'drawplate',1,...       % Draw a plate
    'pixelsize',20,...      % Size of each pixel
    'transparency',0.3,...       % Plate transpanrency
    'drawellipse',0,...     % Remove ellipse
    'circularsamp',0,...     % Circular sampling
    'camlight',3,...          % Number of light sources
    'lattice',1,...,
    'viewangle',viewangle);     % view angle
hold off
axis equal;
axis off
view(viewangle)


h = subplot(2,4,5);
axis off
plot_stokes_ellipses_3dquiver_lattice(h, Stokes, xx, yy, ...
    'abscolmap', ellipses.abscolmap, ...
    'undersamp', ellipses.sampling, ...
    'scale', ellipses.scale, ...
    'back', [1,1,1], ...
    'linewidth', ellipses.linewidth, ...
    'cmap', cm.ellip, 'fill', 1, ...
    'hsv', 0, ...
    'quiver', 0, ...
    'stemratio',0.3,...     % Stem length:Arrow length
    'stemwidth', 5, ...     % width of arrow
    'stemlength',2.5,...      % length of arrow
    'zoffset', 0.25,...     % Whenever plot a plate there should be a z offset to remove black points
    'drawplate',1,...       % Draw a plate
    'pixelsize',20,...      % Size of each pixel
    'transparency',0.3,...       % Plate transpanrency
    'drawellipse',0,...     % Remove ellipse
    'circularsamp',0,...     % Circular sampling
    'camlight',3,...          % Number of light sources
    'lattice',1,...,
    'viewangle',viewangle);     % view angle
hold off
axis equal;
axis off
view(viewangle)



%% Quiver Only
figure(1)
h = subplot(2,4,2);
axis off
plot_stokes_ellipses_3dquiver_lattice(h, Stokes, xx, yy, ...
    'abscolmap', ellipses.abscolmap, ...
    'undersamp', ellipses.sampling, ...
    'scale', ellipses.scale, ...
    'back', [1,1,1], ...
    'linewidth', ellipses.linewidth, ...
    'cmap', cm.ellip, 'fill', 1, ...
    'hsv', 1, ...
    'quiver', 1, ...
    'stemratio',0.3,...     % Stem length:Arrow length
    'stemwidth', 5, ...     % width of arrow
    'stemlength',2.5,...      % length of arrow
    'zoffset', 0,...
    'drawplate',0,...       % Draw a plate
    'pixelsize',20,...      % Size of each pixel
    'transparency',0.3,...       % Plate transpanrency
    'drawellipse',0,...     % Remove ellipse
    'circularsamp',0,...     % Circular sampling
    'camlight',3,...          % Number of light sources
    'viewangle',viewangle,...% view angle
    'lattice',1,...
    'whiteup',whiteup);
hold off
axis equal;
axis off
view(viewangle)
figure(1)
h = subplot(2,4,6);
axis off
plot_stokes_ellipses_3dquiver_lattice(h, Stokes, xx, yy, ...
    'abscolmap', ellipses.abscolmap, ...
    'undersamp', ellipses.sampling, ...
    'scale', ellipses.scale, ...
    'back', [1,1,1], ...
    'linewidth', ellipses.linewidth, ...
    'cmap', cm.ellip, 'fill', 1, ...
    'hsv', 0, ...
    'quiver', 1, ...
    'stemratio',0.3,...     % Stem length:Arrow length
    'stemwidth', 5, ...     % width of arrow
    'stemlength',2.5,...      % length of arrow
    'zoffset', 0,...
    'drawplate',0,...       % Draw a plate
    'pixelsize',20,...      % Size of each pixel
    'transparency',0.3,...       % Plate transpanrency
    'drawellipse',0,...     % Remove ellipse
    'circularsamp',0,...     % Circular sampling
    'camlight',3,...          % Number of light sources
    'viewangle',viewangle,...% view angle
    'lattice',1, ...
    'whiteup',whiteup);
hold off
axis equal;
axis off
view(viewangle)



%% 2D Regular colormap & HSV

sfigure(1);
h = subplot(2, 4, 3);
plot_stokes_ellipses_3dquiver_lattice(h, Stokes, xx, yy, ...
    'abscolmap', ellipses.abscolmap, ...
    'undersamp', 36, ...
    'scale', ellipses.scale, ...
    'back', ellipses.back, ...
    'linewidth', ellipses.linewidth, ...
    'cmap', cm.ellip, 'fill', 1, ...
    'hsv', 1,...
    'lattice',1);
hold off
axis equal;
axis off
view(viewangle)
h = subplot(2, 4, 7);
plot_stokes_ellipses_3dquiver_lattice(h, Stokes, xx, yy, ...
    'abscolmap', ellipses.abscolmap, ...
    'undersamp', 36, ...
    'scale', ellipses.scale, ...
    'back', ellipses.back, ...
    'linewidth', ellipses.linewidth, ...
    'cmap', cm.ellip, 'fill', 1,...
    'lattice',1);
hold off
axis equal;
axis off
view(viewangle)


end
