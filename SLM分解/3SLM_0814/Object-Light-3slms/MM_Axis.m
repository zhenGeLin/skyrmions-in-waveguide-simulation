close;clc;close all
%%data import
%load('/Users/bingo/Desktop/超哥实验/20230319/MM_pi4.mat');


%%降采样
gap =4;
for ii=1:4
    for jj=1:4      
        eval(strcat("m"+string(ii)+string(jj)+'='+"m"+string(ii)+string(jj)+'(1:'+string(gap)+':end,1:'+string(gap)+':end);'));
    end
end


%% Mueller matrix
sizes = size(m11,1);
M = cell(sizes,sizes);

% for n = 1:sizes
%     for m = 1:sizes
%         M{n,m}(1,1)=m11(n,m); M{n,m}(1,2)=m12(n,m); M{n,m}(1,3)=m13(n,m); M{n,m}(1,4)=m14(n,m);
%         M{n,m}(2,1)=m21(n,m); M{n,m}(2,2)=m22(n,m); M{n,m}(2,3)=m23(n,m); M{n,m}(2,4)=m24(n,m);
%         M{n,m}(3,1)=m31(n,m); M{n,m}(3,2)=m32(n,m); M{n,m}(3,3)=m33(n,m); M{n,m}(3,4)=m34(n,m);
%         M{n,m}(4,1)=m41(n,m); M{n,m}(4,2)=m42(n,m); M{n,m}(4,3)=m43(n,m); M{n,m}(4,4)=m44(n,m);
%     end
% end


for n = 1:sizes
    for m = 1:sizes
        M{n,m}(1,1)=m11(n,m); M{n,m}(2,1)=m12(n,m); M{n,m}(3,1)=m13(n,m); M{n,m}(4,1)=m14(n,m);
        M{n,m}(2,1)=m12(n,m); M{n,m}(2,2)=m22(n,m); M{n,m}(3,2)=m23(n,m); M{n,m}(4,2)=m24(n,m);
        M{n,m}(3,1)=m13(n,m); M{n,m}(2,3)=m32(n,m); M{n,m}(3,3)=m33(n,m); M{n,m}(4,3)=m34(n,m);
        M{n,m}(4,1)=m14(n,m); M{n,m}(2,4)=m42(n,m); M{n,m}(3,4)=m43(n,m); M{n,m}(4,4)=m44(n,m);
    end
end


% for n = 1:sizes
%     for m = 1:sizes
%         M{n,m}(1,1)=roundn(m11(n,m),-4) ; M{n,m}(1,2)=roundn(m12(n,m),-4) ; M{n,m}(1,3)=roundn(m13(n,m),-4) ; M{n,m}(1,4)=roundn(m14(n,m),-4) ;
%         M{n,m}(2,1)=roundn(m21(n,m),-4) ; M{n,m}(2,2)=roundn(m22(n,m),-4) ; M{n,m}(2,3)=roundn(m23(n,m),-4) ; M{n,m}(2,4)=roundn(m24(n,m),-4) ;
%         M{n,m}(3,1)=roundn(m31(n,m),-4) ; M{n,m}(3,2)=roundn(m32(n,m),-4) ; M{n,m}(3,3)=roundn(m33(n,m),-4) ; M{n,m}(3,4)=roundn(m34(n,m),-4) ;
%         M{n,m}(4,1)=roundn(m41(n,m),-4) ; M{n,m}(4,2)=roundn(m42(n,m),-4) ; M{n,m}(4,3)=roundn(m43(n,m),-4) ; M{n,m}(4,4)=roundn(m44(n,m),-4) ;
%     end
% end


%% 提取MM的axis
s1 = zeros(sizes,sizes);
s2 = zeros(sizes,sizes);
s3 = zeros(sizes,sizes);
Retar = zeros(sizes,sizes);
S_eig = cell(sizes,sizes);

mR=cell(sizes,sizes);

% for n = 1:sizes
%     for m = 1:sizes
%             delta = acos((trace(M{n,m})/2)-1);
%             Retar(n,m) =  abs(delta) ;
%             mR = M{n,m}(2:4,2:4);
%             m_LR = mR;
%                     
%             A =  m_LR;
% 
%             % 指定特征值为2
%             lambda = 1;
% 
%             % 计算矩阵A对应于特征值2的特征向量
%             [V, D] = eig(A);
%             idx = find(diag(D) == lambda);
%             eigenvector = V(:, idx);
%             
%             s11 = V(1,1);
%             s22 = V(2,1);
%             s33 = V(3,1);
%             s1(n,m)=real(s11);
%             s2(n,m)=real(s22);
%             s3(n,m)=real(s33); 
%             
%             if s1(n,m)>1
%                 s1(n,m)=1;
%             elseif s1(n,m)<-1
%                 s1(n,m)=-1;
%             end
%             
%             if s2(n,m)>1
%                 s2(n,m)=1;
%             elseif s2(n,m)<-1
%                 s2(n,m)=-1;
%             end
%             
%              if s3(n,m)>1
%                 s3(n,m)=1;
%             elseif s3(n,m)<-1
%                 s3(n,m)=-1;
%              end
%             
%            S_eig{n,m}=[1;s1(n,m);s2(n,m);s3(n,m)];
%             
%     end
% end


for n = 1:sizes
    for m = 1:sizes

%            delta = 2*pi-acos((trace(M{n,m})/2)-1);
           delta = acos((trace(M{n,m})/2)-1);
            
            if abs(delta) >2*pi
                Retar(n,m) =  abs(delta) -2*pi ;
            end
            
            Retar(n,m) =  abs(delta) ;
            
            mR = M{n,m}(2:4,2:4);
            m_LR = mR;
            s11 = 1/(2 * sin(delta)) * (m_LR(2,3) - m_LR(3,2));
            s22 = 1/(2 * sin(delta)) * (m_LR(3,1) - m_LR(1,3));
            s33 = 1/(2 * sin(delta)) * (m_LR(1,2) - m_LR(2,1));
%           s1(n,m)=sign(real(s11))*abs(s11);
%           s2(n,m)=sign(real(s22))*abs(s22);
%           s3(n,m)=sign(real(s33))*abs(s33); 
            s1(n,m)=real(s11);
            s2(n,m)=real(s22);
            s3(n,m)=real(s33);             
            if s1(n,m)>1
                s1(n,m)=1;
            elseif s1(n,m)<-1
                s1(n,m)=-1;
            end
            
            if s2(n,m)>1
                s2(n,m)=1;
            elseif s2(n,m)<-1
                s2(n,m)=-1;
            end
            
             if s3(n,m)>1
                s3(n,m)=1;
            elseif s3(n,m)<-1
                s3(n,m)=-1;
             end
            
           S_eig{n,m}=[1;s1(n,m);s2(n,m);s3(n,m)];



    end
end

%% smooth the axis
[ROW,COL] = size(s1); 

s1_smooth = zeros(ROW,COL);
s2_smooth = zeros(ROW,COL);
s3_smooth = zeros(ROW,COL);
Retar_smooth=zeros(ROW,COL);
S_eig_smooth = cell(ROW,COL);

%% 中值滤波大小
smooth_size = 10;

 s1_smooth = medfilt2(s1,[20 20]);
 s2_smooth = medfilt2(s2,[20 20]);
 s3_smooth = medfilt2(s3,[20 20]);
 Retar_smooth=medfilt2( Retar,[20 20]);

for r=1:ROW
    for c=1:COL 
        S_eig_smooth{r,c}=[1;s1_smooth(r,c);s2_smooth(r,c);s3_smooth(r,c)];
     end
end




% 
% for r = smooth_size-1:ROW-(smooth_size-1)
%     for c = smooth_size-1:COL-(smooth_size-1)
%     
%         median3x3 =[s1(r-1,c-1)    s1(r-1,c) s1(r-1,c+1)
%                      s1(r,c-1)      s1(r,c)      s1(r,c+1)
%                      s1(r+1,c-1)      s1(r+1,c) s1(r+1,c+1)];
%         sort1 = sort(median3x3, 2, 'descend');
%         sort2 = sort([sort1(1), sort1(4), sort1(7)], 'descend');
%         sort3 = sort([sort1(2), sort1(5), sort1(8)], 'descend');
%         sort4 = sort([sort1(3), sort1(6), sort1(9)], 'descend');
%         mid_num = sort([sort2(3), sort3(2), sort4(1)], 'descend');
%         s1_smooth(r,c) = mid_num(2);
% 
%      end
% end
% 
% for r = smooth_size-1:ROW-(smooth_size-1)
%     for c = smooth_size-1:COL-(smooth_size-1)
%     
%         median3x3 =[s2(r-1,c-1)    s2(r-1,c) s2(r-1,c+1)
%                      s2(r,c-1)      s2(r,c)      s2(r,c+1)
%                      s2(r+1,c-1)      s2(r+1,c) s2(r+1,c+1)];
%         sort1 = sort(median3x3, 2, 'descend');
%         sort2 = sort([sort1(1), sort1(4), sort1(7)], 'descend');
%         sort3 = sort([sort1(2), sort1(5), sort1(8)], 'descend');
%         sort4 = sort([sort1(3), sort1(6), sort1(9)], 'descend');
%         mid_num = sort([sort2(3), sort3(2), sort4(1)], 'descend');
%         s2_smooth(r,c) = mid_num(2);
% 
%      end
%  end
% 
% for r = smooth_size-1:ROW-(smooth_size-1)
%     for c = smooth_size-1:COL-(smooth_size-1)
%     
%         median3x3 =[s1(r-1,c-1)    s1(r-1,c) s1(r-1,c+1)
%                      s1(r,c-1)      s1(r,c)      s1(r,c+1)
%                      s1(r+1,c-1)      s1(r+1,c) s1(r+1,c+1)];
%         sort1 = sort(median3x3, 2, 'descend');
%         sort2 = sort([sort1(1), sort1(4), sort1(7)], 'descend');
%         sort3 = sort([sort1(2), sort1(5), sort1(8)], 'descend');
%         sort4 = sort([sort1(3), sort1(6), sort1(9)], 'descend');
%         mid_num = sort([sort2(3), sort3(2), sort4(1)], 'descend');
%         s1_smooth(r,c) = mid_num(2);
% 
%      end
%  end
%  
% for r = smooth_size-1:ROW-(smooth_size-1)
%     for c = smooth_size-1:COL-(smooth_size-1)
%     
%         median3x3 =[s3(r-1,c-1)    s3(r-1,c) s3(r-1,c+1)
%                      s3(r,c-1)      s3(r,c)      s3(r,c+1)
%                      s3(r+1,c-1)      s3(r+1,c) s3(r+1,c+1)];
%         sort1 = sort(median3x3, 2, 'descend');
%         sort2 = sort([sort1(1), sort1(4), sort1(7)], 'descend');
%         sort3 = sort([sort1(2), sort1(5), sort1(8)], 'descend');
%         sort4 = sort([sort1(3), sort1(6), sort1(9)], 'descend');
%         mid_num = sort([sort2(3), sort3(2), sort4(1)], 'descend');
%         s3_smooth(r,c) = mid_num(2);
%         
%         S_eig_smooth{r,c}=[1;s1_smooth(r,c);s2_smooth(r,c);s3_smooth(r,c)];
%      end
% end
%  
% 
% 
%   for r = 1:ROW
%     for c = 1:smooth_size-1
%         S_eig_smooth{r,c}=S_eig{r,c};
%     end
%   end
%   
%   for r = 1:ROW
%     for c = COL-(smooth_size-1):COL
%         S_eig_smooth{r,c}=S_eig{r,c};
%     end
%   end
%   
%    for r = 1:smooth_size-1
%    for c = 1:COL
%         S_eig_smooth{r,c}=S_eig{r,c};
%     end
%    end
% 
%    for r = ROW-(smooth_size-1):ROW
%    for c = 1:COL
%         S_eig_smooth{r,c}=S_eig{r,c};
%     end
%    end
%   

%% plot figure

figure;
scale1 = 0.010;
gap1 = 0.028;
plot_ellipisoid(S_eig,scale1,gap1,0);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title("S-eig");

figure;
imagesc(Retar);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title("S-Retar");



figure;
scale1 = 0.010;
gap1 = 0.028;
plot_ellipisoid(S_eig_smooth,scale1,gap1,0);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title("S-eig-smooth");

figure;
imagesc(Retar_smooth);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title("S-Retar-smooth");

figure;
imagesc(Retar_smooth);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title("S-eig-Retar-smooth");
hold on;
plot_ellipisoid(S_eig_smooth,scale1,gap1,0);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');



%% 平滑前
sx=zeros(sizes,sizes);
sy=zeros(sizes,sizes);
sz=zeros(sizes,sizes);

for ii=1:sizes
    for jj =1:sizes
        
        sx(ii,jj)=S_eig{ii,jj}(2,1);
        sy(ii,jj)=S_eig{ii,jj}(3,1);
        sz(ii,jj)=S_eig{ii,jj}(4,1);
        
    end
end




Nseg=length(sx);

R_range=zeros(sizes,sizes);

for n=1:sizes
    for m=1:sizes
        R_range(n,m) = sqrt((n-ceil((sizes+1)/2))^2+(m-ceil((sizes+1)/2))^2);%存储半径
    end
end

Nseg=length(sx);

ztheta=zeros(Nseg,Nseg);
ztheta1=zeros(Nseg,Nseg);

for ii=1:Nseg
    for jj=1:Nseg
        
%        if  R_range(ii,jj) <= (sizes+1)/2 
       s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);
       


      if  atan2(s2,s1)>=0         
          azim=atan2(s2,s1);
         
      else
          azim=atan2(s2,s1)+2*pi;
          
      end
          
%        if azim>=pi
%               azim=azim-pi;
%        elseif azim<=-pi
%                   azim=azim+pi;
%        end

       azim=azim/(2*pi);
       
       ztheta(ii,jj)=azim;
       
%        end
    end
end

% ztheta1 = mapminmax(ztheta, 0, 1);

ztheta1 = ztheta;

figure;
h4=subplot(1,1,1);
p4= get(h4, 'pos');
p4(3) =0.5;p4(4)=0.5;
set(h4, 'pos', p4);hold on;
axis equal;
xlim([0 Nseg]);
ylim([0 Nseg]);

%% 降采样画图
for ii=1:Nseg
    for jj=1:Nseg
        
%         if  R_range(ii,jj) <= (sizes+1)/2 
         s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);

      
        if s3<0
            
            color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.35*(s3).^3)]);
        else
            color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.45*(s3))]);
        end
        
         plot(jj,ii,'.','Color',color,'MarkerSize',10);axis ij

%         end
    end
end

set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colorbar;colormap('HSV');
set(gcf,'InvertHardCopy','off');title('Skyrmion-orientation')

%% 平滑后
sx=zeros(sizes,sizes);
sy=zeros(sizes,sizes);
sz=zeros(sizes,sizes);

for ii=1:sizes
    for jj =1:sizes
        
        sx(ii,jj)=S_eig_smooth{ii,jj}(2,1);
        sy(ii,jj)=S_eig_smooth{ii,jj}(3,1);
        sz(ii,jj)=S_eig_smooth{ii,jj}(4,1);
        
    end
end




Nseg=length(sx);

R_range=zeros(sizes,sizes);

for n=1:sizes
    for m=1:sizes
        R_range(n,m) = sqrt((n-ceil((sizes+1)/2))^2+(m-ceil((sizes+1)/2))^2);%存储半径
    end
end

Nseg=length(sx);

ztheta=zeros(Nseg,Nseg);
ztheta1=zeros(Nseg,Nseg);

for ii=1:Nseg
    for jj=1:Nseg
        
%        if  R_range(ii,jj) <= (sizes+1)/2 
       s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);
       


      if  atan2(s2,s1)>=0         
          azim=atan2(s2,s1);
         
      else
          azim=atan2(s2,s1)+2*pi;
          
      end
          
%        if azim>=pi
%               azim=azim-pi;
%        elseif azim<=-pi
%                   azim=azim+pi;
%        end

       azim=azim/(2*pi);
       
       ztheta(ii,jj)=azim;
       
%        end
    end
end

% ztheta1 = mapminmax(ztheta, 0, 1);

ztheta1 = ztheta;

figure;
h4=subplot(1,1,1);
p4= get(h4, 'pos');
p4(3) =0.5;p4(4)=0.5;
set(h4, 'pos', p4);hold on;
axis equal;
xlim([0 Nseg]);
ylim([0 Nseg]);

%% 降采样画图
for ii=1:Nseg
    for jj=1:Nseg
        
%         if  R_range(ii,jj) <= (sizes+1)/2 
         s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);

      
         
        if s3<0
             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(s3).^3)]);
        else
            color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(s3))]);
        end
        
%             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.35*(s3).^3)]);
%         else
%             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.45*(s3))]);
%         end
        
         plot(jj,ii,'.','Color',color,'MarkerSize',10);axis ij

%         end
    end
end

set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colorbar;colormap('HSV');
set(gcf,'InvertHardCopy','off');title('Skyrmion-orientation')

save('Retar.mat','Retar');
save('S_eig.mat','S_eig');