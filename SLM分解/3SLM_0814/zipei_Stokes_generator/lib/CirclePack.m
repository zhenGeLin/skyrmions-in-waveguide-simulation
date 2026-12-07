function [xpack,ypack,radius]=CirclePack(numcircle)
% numcircle = 1;
addpath('CirclesPackedInCircle')
addpath('CirclesPackedInCircle/coords')
fileName = ['cci',num2str(numcircle),'.txt'];
fileID = fopen(fileName,'r');
formatSpec = '%f';
A = fscanf(fileID,formatSpec);
A_ = reshape(A,3,length(A)/3);
xpack = A_(2,:);
ypack = A_(3,:);

fileID = fopen('radius.txt','r');
B = fscanf(fileID,formatSpec);
B_ = reshape(B,2,length(B)/2);
radius = B_(2,B_(1,:)==numcircle);