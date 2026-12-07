clear;clc;close all
%% loading data
load('/Users/bingo/Desktop/20230118/20230120/Light_skyrmion_3SLMs/LSkyrMue_delta.mat')
load('/Users/bingo/Desktop/20230118/20230120/Light_skyrmion_3SLMs/LSkyrMue_theta.mat')
figure;
imagesc(delta2);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colormap('jet');
figure;
theta3=theta2/pi*180;
imagesc(theta3);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colormap('jet');
figure;
theta3=theta2/pi*180;
imagesc(theta3);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colormap('HSV');

%%
[k,j]=size(delta2);

sizes=k;

Nseg=length(delta2);

ztheta=zeros(Nseg,Nseg);
ztheta1=zeros(Nseg,Nseg);

for ii=1:Nseg
    for jj=1:Nseg      


      if  theta2(ii,jj)*2>=0 && theta2(ii,jj)*2 <=pi          
          azim=theta2(ii,jj)*2-pi;
         
      elseif theta2(ii,jj)*2>=-pi && theta2(ii,jj)*2<=0
          azim=theta2(ii,jj)*2+pi;
          
      end
             
       azim=azim/(2*pi);
       
       ztheta(ii,jj)=azim;

    end
end

ztheta1 = ztheta;
figure;
h4=subplot(1,1,1);
p4= get(h4, 'pos');
p4(3) =0.4;p4(4)=0.45;
set(h4, 'pos', p4);hold on;
axis equal;
xlim([0 Nseg]);
ylim([0 Nseg]);

for ii=1:Nseg
    for jj=1:Nseg
        

           s3=delta2(ii,jj)/pi;

            color=hsl2rgb([ztheta1(ii,jj) 1 s3]);

         plot(jj,ii,'.','Color',color,'MarkerSize',10);axis ij


    end
end

set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colorbar;colormap('HSV');set(gca,'CLim',[-90,90])
set(gcf,'InvertHardCopy','off');title('MM-Retar-Axis-HSV')
