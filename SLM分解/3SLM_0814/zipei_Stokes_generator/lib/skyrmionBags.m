function [Stokes2,stokes_cell] = skyrmionBags(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup,whiteup,Nslm,ringorder,numbags,Ringwidth_outer,Ringwidth_inner,R_inner)
%% Parameters
% Nslm = 200; % number of pixels of SLM is Nslm*Nslm
if numbags(2)~=0
    R1 = R_inner;   % radius of the first skymion bag
else
    R1 = 1;
end
R2 = 1;     % radius of the second skymion bag fix at 1
viewangle = [0 90];
XYlimit = 1*R2;
xlimit = [-XYlimit XYlimit];
ylimit = [-XYlimit XYlimit];
%% Calculate the first layer
% Ring of the first layer
[Stokes_out,r_in,rr_in,mx_back,my_back,mz_back] = skyrmion_ring(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,-centerup,Nslm,ringorder,R1,Ringwidth_inner);
% [Stokes_out] = skyrmion_ring(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup,Nslm,ringorder);
% Get the position and radius of each skyrmion first layer
numcircle1 = numbags(1);
[xpack,ypack,radius]=CirclePack(numcircle1);
radius = radius*r_in;
% radius = 1;
xpack = xpack*r_in;
ypack = ypack*r_in;

% Work out Stokes sampling across the inner layer region first layer
% Rotation
u = RotateAxis/sqrt(sum(RotateAxis.^2));      % A unit vector
RotationMatrix = [cos(RotateTheta)+u(1)^2*(1-cos(RotateTheta)) u(1)*u(2)*(1-cos(RotateTheta))-u(3)*sin(RotateTheta) u(1)*u(3)*(1-cos(RotateTheta))+u(2)*sin(RotateTheta);...
    u(2)*u(1)*(1-cos(RotateTheta))+u(3)*sin(RotateTheta) cos(RotateTheta)+u(2)^2*(1-cos(RotateTheta)) u(2)*u(3)*(1-cos(RotateTheta))-u(1)*sin(RotateTheta);...
    u(3)*u(1)*(1-cos(RotateTheta))-u(2)*sin(RotateTheta) u(3)*u(2)*(1-cos(RotateTheta))+u(1)*sin(RotateTheta) cos(RotateTheta)+u(3)^2*(1-cos(RotateTheta))];


% N = ceil(Nslm*radius/R2);    %  number of surfaces in each skyrmion
N = Nslm;
dd = linspace(-radius, radius, N);
[xq, yq] = meshgrid(dd, dd);
[phiq,rq] = cart2pol(xq,yq);
rr = sqrt(xq.^2 + yq.^2) <= radius;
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
            theta = pi-pi*rq(i,j)/radius;    % Angle of the skyrmion centre
        else
            theta = pi*rq(i,j)/radius;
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
xq_bags = zeros(size(xq_,1),size(xq_,2),length(xpack));
yq_bags = zeros(size(yq_,1),size(yq_,2),length(xpack));
zq_bags = zeros(size(zq_,1),size(zq_,2),length(xpack));
mx_bags = zeros(size(rq,1),size(rq,2),length(xpack));
my_bags = zeros(size(rq,1),size(rq,2),length(xpack));
mz_bags = zeros(size(rq,1),size(rq,2),length(xpack));
S_bags = zeros(3,size(rq,1)*size(rq,2),length(xpack));
for index = 1:length(xpack)
    xq_temp = xq_skyr+xpack(index);
    yq_temp = yq_skyr+ypack(index);
    zq_temp = zq_skyr;
    limit = xq_temp>xlimit(1)&xq_temp<xlimit(2)&yq_temp>ylimit(1)&yq_temp<ylimit(2);
    %     xq_temp(~limit) = nan;
    %     yq_temp(~limit) = nan;
    %     zq_temp(~limit) = nan;
    xq_bags(:,:,index) = xq_temp;
    yq_bags(:,:,index) = yq_temp;
    zq_bags(:,:,index) = zq_temp;
    mx_temp = mx_;
    my_temp = my_;
    mz_temp = mz_;
    %     mx_temp(~limit) = nan;
    %     my_temp(~limit) = nan;
    %     mz_temp(~limit) = nan;
    mx_bags(:,:,index) = mx_temp;
    my_bags(:,:,index) = my_temp;
    mz_bags(:,:,index) = mz_temp;

    S = [mx_temp(:)'; my_temp(:)'; mz_temp(:)'];

    S_bags(:,:,index) = S;

end


Stokes_in = zeros(3,Nslm*Nslm);
stokes_cell = cell(Nslm,Nslm);
Xslm = linspace(xlimit(1),xlimit(2),Nslm);
Yslm = linspace(xlimit(1),xlimit(2),Nslm);
[xslm_, yslm_] = meshgrid(Xslm, Yslm);
xq_bags_temp = reshape(xq_bags,1,size(xq_bags,1)*size(xq_bags,2)*size(xq_bags,3));
yq_bags_temp = reshape(yq_bags,1,size(yq_bags,1)*size(yq_bags,2)*size(yq_bags,3));
xslm = reshape(xslm_,1,size(xslm_,1)*size(xslm_,2));
yslm = reshape(yslm_,1,size(yslm_,1)*size(yslm_,2));
S_bags_temp = reshape(S_bags,size(S_bags,1),size(S_bags,2)*size(S_bags,3));
index = zeros(1,length(xslm));

% A mask for the skyrmions to exist inside the ring
maskpack_ = zeros(length(xpack),length(xslm));
for ipack = 1:length(xpack)
    maskpack_(ipack,:) = sqrt(abs(xslm-xpack(ipack)).^2+abs(yslm-ypack(ipack)).^2)<radius;
end
maskpack = logical(sum(maskpack_,1));
% fill the inside with skymion, otherwise fill with backgound
for islm = 1:length(xslm)
    Stokes_in(1,islm) = mx_back;
    Stokes_in(2,islm) = my_back;
    Stokes_in(3,islm) = mz_back;
    if maskpack(islm)
        [~,index(islm)] = min(abs(xslm(islm)-xq_bags_temp)+abs(yslm(islm)-yq_bags_temp));
        Stokes_in(:,islm) = S_bags_temp(:,index(islm));
    end
end


% Collect both inner region and outer region
% Stokes = Stokes_out;
% Stokes(rr_in) = Stokes_in(rr_in);
Stokes_in1 = reshape(Stokes_in,3,Nslm,Nslm);
Stokes_out1 = reshape(Stokes_out,3,Nslm,Nslm);



%% Calculate the second layer
if numbags(2)~=0
    [Stokes_out2,r_in2,rr_R1,mx_back,my_back,mz_back] = skyrmion_ring(p,m,gamma+pi,RotateAxis,RotateTheta,Beta_Angle,centerup,Nslm,ringorder,R2,Ringwidth_outer);
    % Coordinates for the skyrmions in the second layer
    %     pgon1 = nsidedpoly(numbags(2));
    %     xpgon = pgon1.Vertices(:,1);
    %     ypgon = pgon1.Vertices(:,2);
    rho = 1;
    theta = 0:2*pi/numbags(2):2*pi-2*pi/numbags(2);
    [xpgon,ypgon] = pol2cart(theta,rho);


    % Work out Stokes sampling across the inner layer region second layer
%     % radius of the second layer skyrmions are fixed
%     radius = 0.2;
    % when overlapping
    if numbags(2) == 1
        radius = (r_in2-R1)/2;
    else
        radius = min(sin(pi/numbags(2))/(1-sin(pi/numbags(2)))*R1,((r_in2-R1)/2));
    end
    %     x = (numbags(2)-2)/(2*numbags(2));
    %     radius = min(cos(x)/(1-cos(x))*(r_in2+R1)/2,0.2);
    % Position in between two rings
    xpack = xpgon*(r_in2+R1)/2;
    ypack = ypgon*(r_in2+R1)/2;
%     N = ceil(Nslm*radius/R2);    %  number of surfaces in each skyrmion
    N = Nslm;
    dd = linspace(-radius, radius, N);
    [xq, yq] = meshgrid(dd, dd);
    [phiq,rq] = cart2pol(xq,yq);
    rr = sqrt(xq.^2 + yq.^2) <= radius;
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
                theta = pi-pi*rq(i,j)/radius;    % Angle of the skyrmion centre
            else
                theta = pi*rq(i,j)/radius;
            end
            %         theta = pi-theta;
            matrix = RotationMatrix*[cos(m*phiq(i,j)+gamma+pi)*sin(p*theta);...
                sin(m*phiq(i,j)+gamma+pi)*sin(p*theta);...
                -centerup*cos(p*theta)];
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
    xq_bags = zeros(size(xq_,1),size(xq_,2),length(xpack));
    yq_bags = zeros(size(yq_,1),size(yq_,2),length(xpack));
    zq_bags = zeros(size(zq_,1),size(zq_,2),length(xpack));
    mx_bags = zeros(size(rq,1),size(rq,2),length(xpack));
    my_bags = zeros(size(rq,1),size(rq,2),length(xpack));
    mz_bags = zeros(size(rq,1),size(rq,2),length(xpack));
    S_bags = zeros(3,size(rq,1)*size(rq,2),length(xpack));
    for index = 1:length(xpack)
        xq_temp = xq_skyr+xpack(index);
        yq_temp = yq_skyr+ypack(index);
        zq_temp = zq_skyr;
        %         limit = xq_temp>xlimit(1)&xq_temp<xlimit(2)&yq_temp>ylimit(1)&yq_temp<ylimit(2);
        %     xq_temp(~limit) = nan;
        %     yq_temp(~limit) = nan;
        %     zq_temp(~limit) = nan;
        xq_bags(:,:,index) = xq_temp;
        yq_bags(:,:,index) = yq_temp;
        zq_bags(:,:,index) = zq_temp;
        mx_temp = mx_;
        my_temp = my_;
        mz_temp = mz_;
        %     mx_temp(~limit) = nan;
        %     my_temp(~limit) = nan;
        %     mz_temp(~limit) = nan;
        mx_bags(:,:,index) = mx_temp;
        my_bags(:,:,index) = my_temp;
        mz_bags(:,:,index) = mz_temp;

        S = [mx_temp(:)'; my_temp(:)'; mz_temp(:)'];

        S_bags(:,:,index) = S;

    end


    Stokes_in2 = zeros(3,Nslm*Nslm);
    %     stokes_cell = cell(Nslm,Nslm);
    Xslm = linspace(xlimit(1),xlimit(2),Nslm);
    Yslm = linspace(xlimit(1),xlimit(2),Nslm);
    [xslm, yslm] = meshgrid(Xslm, Yslm);
    xq_bags_temp = reshape(xq_bags,1,size(xq_bags,1)*size(xq_bags,2)*size(xq_bags,3));
    yq_bags_temp = reshape(yq_bags,1,size(yq_bags,1)*size(yq_bags,2)*size(yq_bags,3));
    xslm = reshape(xslm,1,size(xslm,1)*size(xslm,2));
    yslm = reshape(yslm,1,size(yslm,1)*size(yslm,2));
    S_bags_temp = reshape(S_bags,size(S_bags,1),size(S_bags,2)*size(S_bags,3));
    index = zeros(1,length(xslm));

    % A mask for the skyrmions to exist inside the ring
    maskpack_ = zeros(length(xpack),length(xslm));
    for ipack = 1:length(xpack)
        maskpack_(ipack,:) = sqrt(abs(xslm-xpack(ipack)).^2+abs(yslm-ypack(ipack)).^2)<radius;
    end
    maskpack = logical(sum(maskpack_,1));
    % fill the inside with skymion, otherwise fill with backgound
    for islm = 1:length(xslm)
        Stokes_in2(1,islm) = mx_back;
        Stokes_in2(2,islm) = my_back;
        Stokes_in2(3,islm) = mz_back;
        if maskpack(islm)
            [~,index(islm)] = min(abs(xslm(islm)-xq_bags_temp)+abs(yslm(islm)-yq_bags_temp));
            Stokes_in2(:,islm) = S_bags_temp(:,index(islm));
        end
    end



    % Collect the Stokes two layers
    Stokes = Stokes_out2;
    rr_in2 = sqrt(xslm.^2+yslm.^2) <= r_in2;
    rr_R1 = sqrt(xslm.^2+yslm.^2) <= R1;
    rr_in = sqrt(xslm.^2+yslm.^2) <= r_in;
    
    Stokes(1,rr_in2) = Stokes_in2(1,rr_in2);
    Stokes(2,rr_in2) = Stokes_in2(2,rr_in2);
    Stokes(3,rr_in2) = Stokes_in2(3,rr_in2);
    Stokes(1,rr_R1) = Stokes_out1(1,rr_R1);
    Stokes(2,rr_R1) = Stokes_out1(2,rr_R1);
    Stokes(3,rr_R1) = Stokes_out1(3,rr_R1);
    Stokes(1,rr_in) = Stokes_in1(1,rr_in);
    Stokes(2,rr_in) = Stokes_in1(2,rr_in);
    Stokes(3,rr_in) = Stokes_in1(3,rr_in);
    Stokes = reshape(Stokes,3,Nslm*Nslm);

    [Skyrmion_number,Ns2] = skyrm_numb(Stokes);
    Ns2 = -Ns2;
    Skyrmion_number = -Skyrmion_number


else
    % Collect the Stokes one layer
    Stokes = Stokes_out1;
    rr_in = sqrt(xslm.^2+yslm.^2) <= r_in;
    Stokes(1,rr_in) = Stokes_in1(1,rr_in);
    Stokes(2,rr_in) = Stokes_in1(2,rr_in);
    Stokes(3,rr_in) = Stokes_in1(3,rr_in);
    Stokes = reshape(Stokes,3,Nslm*Nslm);

    [Skyrmion_number,Ns2] = skyrm_numb(Stokes);
    Ns2 = -Ns2;
    Skyrmion_number = -Skyrmion_number
end
    % Stokes as matrix
    rr_ = sqrt(xslm.^2+yslm.^2)<=R2;
    Stokes(1,~rr_) = 0;
    Stokes(2,~rr_) = 0;
    Stokes(3,~rr_) = 1;
    Stokes2 = reshape(Stokes,3,Nslm,Nslm);

    % Stokes as Nslm*Nslm{4,1}cell
    for iislm = 1:size(stokes_cell,1)
        for jjslm = 1:size(stokes_cell,2)
            stokes_cell{iislm,jjslm} = [1;Stokes2(:,iislm,jjslm)];
        end
    end



%% Plot In
% Stokes = Stokes_in2;
N = sqrt(size(Stokes,2));
dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
select_colormaps;
% Ringwidth = 0.1;    % Width of the skyrmion ring
% R_in = R_out-Ringwidth;
% pos = [R_out R_out 2*R_in 2*R_in];
h = figure();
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
    'viewangle',viewangle);     % view angle
axis equal;
% axis on
view(viewangle)



end