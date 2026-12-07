function [W,Ns_] = skyrm_numb(stokes,lattice)
if nargin<2
    lattice = 0;
end
% assignin('base','stokes',stokes)
sx = reshape(stokes(1,:),sqrt(size(stokes,2)),sqrt(size(stokes,2)));
sy = reshape(stokes(2,:),sqrt(size(stokes,2)),sqrt(size(stokes,2)));
sz = reshape(stokes(3,:),sqrt(size(stokes,2)),sqrt(size(stokes,2)));
% Keep only circular terms
if lattice ~=1
N = sqrt(numel(sx));
dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
rr = sqrt(xx.^2 + yy.^2) < 1; 
sx(~rr) = nan;
sy(~rr) = nan;
sz(~rr) = nan;
end
%
Ns = zeros(length(sx)-2,length(sx)-2);
for ii=2:(length(sx)-1)
    for jj=2:(length(sx)-1)
        ev=[sx(ii,jj),sy(ii,jj),sz(ii,jj)];
        px=([sx(ii+1,jj),sy(ii+1,jj),sz(ii+1,jj)]-[sx(ii-1,jj),sy(ii-1,jj),sz(ii-1,jj)])/2;
        py=([sx(ii,jj+1),sy(ii,jj+1),sz(ii,jj+1)]-[sx(ii,jj-1),sy(ii,jj-1),sz(ii,jj-1)])/2;
        evxy=cross(px,py);
        Ns(ii-1,jj-1)=dot(ev,evxy);
    end
end
% figure,imagesc(Ns);set(gcf,'Position',[ 500    500   260   260],'InvertHardCopy','off')

W=sum(sum(Ns(~isnan(Ns))))/4/pi;
Ns_ = Ns;
