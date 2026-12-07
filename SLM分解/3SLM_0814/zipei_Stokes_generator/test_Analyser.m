tic
clear all;
addpath('lib');
nrep = 1;
[Stokes_out_,Mueller_matrix,theta_,delta_] = Analyser3X3(1);
save('LR_delta.mat','delta_');
save('LR_theta.mat','theta_');
toc