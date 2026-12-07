clear;close all;clc;

N=100;
Axis1=30;% top-left block
Axis2=45;% top-right block
Axis3=90;% bottom-left block
Axis4=135;% bottom-right block
Retar1=135 /180*pi;
Retar2=90 /180*pi;
Retar3=45 /180*pi;
Retar4=30 /180*pi;

MM_4block_delta = zeros(N); % Create N x N matrix
MM_4block_theta = zeros(N); % Create N x N matrix

% Define the size of each block
block_size = N/2;

Theta_value = [Axis1 Axis2;Axis3 Axis4];
Retar_value = [Retar1 Retar2;Retar3 Retar4];

% loop through the matrix in 2x2 blocks and fill with the user-defined value
for i = 1:2:N
    for j = 1:2:N
        MM_4block_theta(i:i+1,j:j+1) = Theta_value;
        MM_4block_delta(i:i+1,j:j+1) = Retar_value;
    end
end


delta_=MM_4block_delta;
theta_=MM_4block_theta;

figure;
imagesc(delta_);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Retardance');
axis equal;

figure;
imagesc(theta_);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Linear-Axis');
axis equal;


save('MM_4block_delta.mat','delta_');
save('MM_4block_theta.mat','theta_');

