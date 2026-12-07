function [Stokes_out_,Mueller_matrix,theta_out,delta_out] = Analyser3X3(nrep)
nrep = nrep;   % number of repeated units is n*n
a = 1/nrep; % side of one square
xcoords = -1+a:2*a:1-a;
ycoords = -1+a:2*a:1-a;
Nslm = 201; % number of elements of SLM is N*N
theta = linspace(0,180,Nslm);
delta = linspace(0,180,Nslm);
[theta_,delta_] = meshgrid(theta,delta);
XX = linspace(-1,1,Nslm);
YY = linspace(-1,1,Nslm);
[xx,yy] = meshgrid(XX,YY);

N = 201;
dd = linspace(-a, a, N);
[xq, yq] = meshgrid(dd, dd);
Theta_all = zeros(size(theta_,1),size(theta_,2),length(xcoords));
Delta_all = zeros(size(theta_,1),size(theta_,2),length(xcoords));
xq_all = zeros(N,N,length(xcoords)*length(ycoords));
yq_all = zeros(N,N,length(xcoords)*length(ycoords));
count = 1;
for i = 1:length(xcoords)
    for j = 1:length(ycoords)
        xq_all(:,:,count) = xq+xcoords(i);
        yq_all(:,:,count) = yq+ycoords(j);
        Theta_all(:,:,count) = theta_;
        Delta_all(:,:,count) = delta_;
        count = count + 1;
    end
end

Delta_slm = zeros(1,Nslm*Nslm);
Theta_slm = zeros(1,Nslm*Nslm);
xx = reshape(xx,1,Nslm*Nslm);
yy = reshape(yy,1,Nslm*Nslm);
xq_all_temp = reshape(xq_all,1,size(xq_all,1)*size(xq_all,2)*size(xq_all,3));
yq_all_temp = reshape(yq_all,1,size(yq_all,1)*size(yq_all,2)*size(yq_all,3));
Delta_all_temp = reshape(Delta_all,1,size(Delta_all,1)*size(Delta_all,2)*size(Delta_all,3));
Theta_all_temp = reshape(Theta_all,1,size(Theta_all,1)*size(Theta_all,2)*size(Theta_all,3));

% m11 = zeros(1,length(xx));m12 = zeros(1,length(xx));m13 = zeros(1,length(xx));m14 = zeros(1,length(xx));
% m21 = zeros(1,length(xx));m22 = zeros(1,length(xx));m23 = zeros(1,length(xx));m24 = zeros(1,length(xx));
% m31 = zeros(1,length(xx));m32 = zeros(1,length(xx));m33 = zeros(1,length(xx));m34 = zeros(1,length(xx));
% m41 = zeros(1,length(xx));m42 = zeros(1,length(xx));m43 = zeros(1,length(xx));m44 = zeros(1,length(xx));

for islm = 1:length(xx)
    [~,index] = min(abs(xx(islm)-xq_all_temp)+abs(yy(islm)-yq_all_temp));
    Delta_slm(islm) = Delta_all_temp(index);
    Theta_slm(islm) = Theta_all_temp(index);

%     m11(islm) = 1;m12(islm) = 0;m13(islm) = 0;m14(islm) = 0;
%     m21(islm) = 0;m22(islm) = cos(2*theta)^2 + sin(2*theta)^2*cos(delta);m23(islm) = cos(2*theta)*sin(2*theta) - cos(2*theta)*sin(2*theta)*cos(delta);m24(islm) = -sin(2*theta)*sin(delta);
%     m31(islm) = 0;m32(islm) = cos(2*theta)*sin(2*theta) - cos(2*theta)*sin(2*theta)*cos(delta);m33(islm) = sin(2*theta)^2 + cos(2*theta)^2*cos(delta);m34(islm) = cos(2*theta)*sin(delta);
%     m41(islm) = 0;m42(islm) = sin(2*theta)*sin(delta);m43(islm) = sin(2*theta)*sin(delta);m44(islm) = cos(delta);
end
% M_11=reshape(m11,Nslm,Nslm);
% M_12=reshape(m12,Nslm,Nslm);
% M_13=reshape(m13,Nslm,Nslm);
% M_14=reshape(m14,Nslm,Nslm);
% 
% M_21=reshape(m21,Nslm,Nslm);
% M_22=reshape(m22,Nslm,Nslm);
% M_23=reshape(m23,Nslm,Nslm);
% M_24=reshape(m24,Nslm,Nslm);
% 
% M_31=reshape(m31,Nslm,Nslm);
% M_32=reshape(m32,Nslm,Nslm);
% M_33=reshape(m33,Nslm,Nslm);
% M_34=reshape(m34,Nslm,Nslm);
% 
% M_41=reshape(m41,Nslm,Nslm);
% M_42=reshape(m42,Nslm,Nslm);
% M_43=reshape(m43,Nslm,Nslm);
% M_44=reshape(m44,Nslm,Nslm);

M_11=zeros(Nslm,Nslm);
M_12=zeros(Nslm,Nslm);
M_13=zeros(Nslm,Nslm);
M_14=zeros(Nslm,Nslm);

M_21=zeros(Nslm,Nslm);
M_22=zeros(Nslm,Nslm);
M_23=zeros(Nslm,Nslm);
M_24=zeros(Nslm,Nslm);

M_31=zeros(Nslm,Nslm);
M_32=zeros(Nslm,Nslm);
M_33=zeros(Nslm,Nslm);
M_34=zeros(Nslm,Nslm);

M_41=zeros(Nslm,Nslm);
M_42=zeros(Nslm,Nslm);
M_43=zeros(Nslm,Nslm);
M_44=zeros(Nslm,Nslm);

Theta_slm_ = reshape(Theta_slm,Nslm,Nslm);
Delta_slm_ = reshape(Delta_slm,Nslm,Nslm);
% Input Stokes
Stokes_in = [1;0;0;1];
Stokes_out_ = zeros(4,Nslm,Nslm);
for ii = 1:Nslm
    for jj = 1:Nslm
        theta = Theta_slm_(ii,jj)/180*pi;
        delta = Delta_slm_(ii,jj)/180*pi;
%         theta = theta_(ii,jj)/180*pi;
%         delta = delta_(ii,jj)/180*pi;

        M_11(ii,jj) = 1;M_12(ii,jj) = 0;M_13(ii,jj) = 0;M_14(i,jj) = 0;
        M_21(ii,jj) = 0;M_22(ii,jj) = cos(2*theta)^2 + sin(2*theta)^2*cos(delta);M_23(ii,jj) = cos(2*theta)*sin(2*theta) - cos(2*theta)*sin(2*theta)*cos(delta);M_24(ii,jj) = -sin(2*theta)*sin(delta);
        M_31(ii,jj) = 0;M_32(ii,jj) = cos(2*theta)*sin(2*theta) - cos(2*theta)*sin(2*theta)*cos(delta);M_33(ii,jj) = sin(2*theta)^2 + cos(2*theta)^2*cos(delta);M_34(ii,jj) = cos(2*theta)*sin(delta);
        M_41(ii,jj) = 0;M_42(ii,jj) = sin(2*theta)*sin(delta);M_43(ii,jj) = sin(2*theta)*sin(delta);M_44(ii,jj) = cos(delta);
        
        Mueller_matrix_temp = [ (M_11(ii,jj)) (M_12(ii,jj)) (M_13(ii,jj)) (M_14(ii,jj));
                   (M_21(ii,jj)) (M_22(ii,jj)) (M_23(ii,jj)) (M_24(ii,jj));
                   (M_31(ii,jj)) (M_32(ii,jj)) (M_33(ii,jj)) (M_34(ii,jj));
                   (M_41(ii,jj)) (M_42(ii,jj)) (M_43(ii,jj)) (M_44(ii,jj))];
        Stokes_out_(:,ii,jj) = Mueller_matrix_temp*Stokes_in;
   
    end
end
Stokes_out = reshape(Stokes_out_,4,Nslm*Nslm);
Stokes_out = Stokes_out(2:4,:);
delta_out = reshape(Delta_slm,Nslm,Nslm);
theta_out = reshape(Theta_slm,Nslm,Nslm);
figure()
% x = [XX(1),XX(end)];y = [YY(1),YY(end)];
subplot(3,3,1)
imagesc(theta_out);
axis equal;box off;colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('theta');
subplot(3,3,2)
imagesc(delta_out);
axis equal;box off;colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('delta');
Mueller_matrix = [ (M_11) (M_12) (M_13) (M_14);
                   (M_21) (M_22) (M_23) (M_24);
                   (M_31) (M_32) (M_33) (M_34);
                   (M_41) (M_42) (M_43) (M_44)];
subplot(3,3,3)
imagesc(Mueller_matrix);
colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('MM-Object');axis equal;

viewangle = [0 90];
% matrix =
% 
% [ 1,                                                                0,                                                                0,                        0]
% [ 0,                       cos(2*theta)^2 + sin(2*theta)^2*cos(delta), cos(2*theta)*sin(2*theta) - cos(2*theta)*sin(2*theta)*cos(delta), -sin(2*theta)*sin(delta)]
% [ 0, cos(2*theta)*sin(2*theta) - cos(2*theta)*sin(2*theta)*cos(delta),                       sin(2*theta)^2 + cos(2*theta)^2*cos(delta),  cos(2*theta)*sin(delta)]
% [ 0,                                          sin(2*theta)*sin(delta),                                         -cos(2*theta)*sin(delta),               cos(delta)]

%% Plot In
% Stokes = Stokes_in2;
N = sqrt(size(Stokes_out,2));
dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
select_colormaps;
% Ringwidth = 0.1;    % Width of the skyrmion ring
% R_in = R_out-Ringwidth;
% pos = [R_out R_out 2*R_in 2*R_in];
h = subplot(3,3,4);
plot_stokes_ellipses_3dquiver_lattice(h, Stokes_out, xx, yy, ...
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
    'viewangle',viewangle, ... % view angle
    'lattice',1);     
axis equal;
% axis on
view(viewangle)

%% Plot In
% Stokes = Stokes_in2;
N = sqrt(size(Stokes_out,2));
dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
select_colormaps;
% Ringwidth = 0.1;    % Width of the skyrmion ring
% R_in = R_out-Ringwidth;
% pos = [R_out R_out 2*R_in 2*R_in];
h = subplot(3,3,5);
plot_stokes_ellipses_3dquiver_lattice(h, Stokes_out, xx, yy, ...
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
    'drawplate',0,...       % Draw a plate
    'pixelsize',20,...      % Size of each pixel
    'transparency',0.3,...       % Plate transpanrency
    'drawellipse',1,...     % Remove ellipse
    'circularsamp',0,...     % Circular sampling
    'camlight',3,...          % Number of light sources
    'viewangle',viewangle, ... % view angle
    'lattice',1);     
axis equal;
% axis on
view(viewangle)
end