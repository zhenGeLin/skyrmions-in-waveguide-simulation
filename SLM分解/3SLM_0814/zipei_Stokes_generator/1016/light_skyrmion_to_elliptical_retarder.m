close all;clc;clear

%% 参数输入
Size=101;% 矩阵大小

order = 1;% 设置方位角重复,m

R_order =1;% 半径方向重复,p

Rotate_phi= 0/180*pi;% 设置旋转角，顺时针方向，整体旋转, y

% 设置沿着半径方向，球order的增加，往圆心方向加为0，往圆外方向增加设置为1
% （note:当设置往圆心加的时候，中心是蓝色开始，往圆外加的时候，中心点是红色）
Beta_Angle=1;

% 设置入射光
%  kai_temp=  0;
%  psai_temp= 0;
% 
%  S_input = [1;
%      cos(kai_temp)*cos(psai_temp);
%      cos(kai_temp)*sin(psai_temp);
%      sin(kai_temp)];
%  

 S_input = [1;
    0;
    0;
    1];

S_output = cell(Size,Size);
 
% 设置SLM等效椭圆延迟器的分布

Retardance_distri=0;

%% 对中心点进行反转（可选择1或者-1），默认1
center_up=1;

% 旋转轴
ux=1;
uy=0;
uz=0;

Rotate_Axis =[ux,uy,uz];

% 绕轴旋转度数/两者变化一致的时候，产生斯格明子的 pattern
% 假设他们的标准pattern都是有个标准的模式，这个模式是我们设置的，设置不同旋转的得到的pattern也不

Rotate_theta = 0 /180*pi;% 控制轴的球旋转，从轴的方向看，逆时针旋转


%% 建立角度的map
newMap = containers.Map('UniformValues',false);

for n=1:Size
    for m=1:Size
        Tag = (ceil((Size+1)/2) - n);
        if  Tag >= 0
            Angle = atan2((-n+((Size+1)/2)),(m-((Size+1)/2)))*180/pi;
        else
            Angle = atan2((-n+((Size+1)/2)),(m-((Size+1)/2)))*180/pi + 360;
        end
         newMap(string(Angle))={};

    end
end

%确定所有key的值

% for i=1:Size
%     for j=1:Size
%          Angle = atan2((-i+((Size+1)/2)),(j-((Size+1)/2)))*180/pi;
%          newMap(string(Angle))={};%当前key的value值;
% end
% end


R_range=zeros(Size,Size);


for n=1:Size
    for m=1:Size

        Tag = (ceil((Size+1)/2) - n);
        if  Tag >= 0
             Angle = atan2((-n+ceil((Size+1)/2)),(m-ceil((Size+1)/2)))*180/pi;
        else
            Angle = atan2((-n+ceil((Size+1)/2)),(m-ceil((Size+1)/2)))*180/pi + 360;
        end
        
        Temp1 = newMap(string(Angle));%之前这个key对应的value
        
        R_range(n,m) = sqrt((n-ceil((Size+1)/2))^2+(m-ceil((Size+1)/2))^2);%存储半径
        
        Temp2 = {{n,m,sqrt((n-ceil((Size+1)/2))^2+(m-ceil((Size+1)/2))^2)}};%当前key的value值
        Temp3 = [Temp1,Temp2];%添加新的进去
        
        newMap(string(Angle))= Temp3; %更新key对应的value

    end
end


%%  将key的值按照从小到大的顺序排列,存储在一个为All_Angle的数组里

All_angle=zeros(1,size(newMap,1));

N_theta = size(newMap,1);
for n=1:N_theta
    All_keys = keys(newMap);
    All_angle(1,n) = str2num(cell2mat(All_keys(1,n)));
end

All_angle=sort(All_angle(1,:));


%% 半径排序
% 获取每个小cell的第三个元素的值（即获取所有不同坐标的半径），按照从小到大排序

for theta_i = 1:N_theta
    
    R_dot = newMap(string(All_angle(1,theta_i)));%特定第i个angle半径上的点集合
    
    R_sort=cell(1,size(R_dot,2));%存储排序好的半径点集合的元组，按半径从小到大排序
    
    x = zeros(1, length(R_dot));
    for j = 1 : length(R_dot)
        x(1,j)=R_dot{1,j}{1,3};%将半径的值取出来存储
    end
    % 对x坐标排序，获取排序索引
    [~, index] = sort(x(1,:));
    % 对这个cell数组排序 
    for j=1:length(R_dot)
    R_sort{1,j}=R_dot{1,index(1,j)};%完成半径方向的排序
    end
 
    R_all_sort{1,theta_i}=R_sort;
    
end


Final_matrix = cell(Size,Size);

Phi_matrix = cell(Size,Size);
Phi_matrix1 = cell(Size,Size);

Final_matrix1 = cell(Size,Size);
Final_matrix2 = cell(Size,Size);

theta=zeros(Size,Size);
delta=zeros(Size,Size);
phi1=zeros(Size,Size);
phi2=zeros(Size,Size);
phi3=zeros(Size,Size);

for theta_i = 1:N_theta
    
    for j=1:length(R_all_sort{1,theta_i})
        
        if  R_range(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) <= (Size+1)/2
        
        ri = R_all_sort{1,theta_i}{1,j}{1,3}/((Size-1)/2);
        

        alpha1=  All_angle(1,theta_i)/360*2*pi;
        
        
      if Beta_Angle == 0
        
      beta1=  (pi - ri*pi);
         
      
      elseif Beta_Angle == 1
             
            
       beta1=  ri*pi;
       
      end        


                  x1 = cos(order*alpha1+Rotate_phi)*sin(R_order*beta1) ;
                  y1 = sin(order*alpha1+Rotate_phi)*sin(R_order*beta1) ;
                  z1 = center_up*cos(R_order*beta1);
        

        
        P_now=[x1;y1;z1];
        
        RotateMatrix = [ cos(Rotate_theta)+ ux^2*(1-cos(Rotate_theta))     ux*uy*(1-cos(Rotate_theta))-uz*sin(Rotate_theta)  ux*uz*(1-cos(Rotate_theta))+uy*sin(Rotate_theta);
                         uy*ux*(1-cos(Rotate_theta))+uz*sin(Rotate_theta)  cos(Rotate_theta)+ uy^2*(1-cos(Rotate_theta))     uy*uz*(1-cos(Rotate_theta))-ux*sin(Rotate_theta);
                         uz*ux*(1-cos(Rotate_theta))-uy*sin(Rotate_theta)  uz*uy*(1-cos(Rotate_theta))+ux*sin(Rotate_theta)  cos(Rotate_theta)+ uz^2*(1-cos(Rotate_theta)) ];

          
        P_pre=inv(RotateMatrix)*P_now;


        % 光的斯格明子缪勒矩阵 快轴方向
%         theta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = (atan2(P_pre(2),P_pre(1))/2)/pi*180; %快轴        
        theta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = atan2(P_pre(2),P_pre(1)); %快轴        
       
        % 光的斯格明子缪勒矩阵 相位延迟

%         if center_up==1
          delta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = pi/2-(acos(P_pre(3)));
          
%         elseif center_up==-1
%          delta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = (acos(P_pre(3)))-pi/2;
%         end
%         
%

        S_skyrmion=[1;
           P_pre(1);
           P_pre(2);
           P_pre(3)];

        
        Final_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = S_skyrmion;
        
        w=1/2*asin(S_skyrmion(4,1));
        alpha=1/2*atan2(S_skyrmion(3,1),S_skyrmion(2,1));
        
        Sin=[1;
        cos(2*w)*cos(2*alpha);
        cos(2*w)*sin(2*alpha);
        sin(2*w)];
    
        Final_matrix1{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = Sin;
%% 对应jones矢量参数

if w ==0 && alpha<0
   beta = -1/2*acos(cos(2*w)*cos(2*alpha)) ;
else 
   beta = 1/2*acos(cos(2*w)*cos(2*alpha)) ;
end

if w==0
 Delta=0;
else
Delta = atan2(tan(2*w),sin(2*alpha));
% Delta = atan(tan(2*w)/(sin(2*alpha)+0.00001));

end
% Delta =0;

alpha2=1/2*atan(tan(2*beta)*cos(Delta));

w2=1/2*asin(sin(2*beta)*sin(Delta));

Sin2=[1;
    cos(2*w2)*cos(2*alpha2);
    cos(2*w2)*sin(2*alpha2);
    sin(2*w2)];

J_in=[cos(beta);sin(beta)*exp(i*Delta)];

sigama1 =[1 0;0 -1];
sigama2 =[0 1 ;1 0];
sigama3 =[0 i;-i 0];

S_in3= [1; J_in'*sigama1*J_in;J_in'*sigama2*J_in;J_in'*sigama3*J_in];

Final_matrix2{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = S_in3;



%% Elliptical retarder 的琼斯矩阵
 delta1 = delta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2});%% 椭圆延迟器的相位延迟值
 %  delta1 = pi/2;

%快慢轴延迟各一半
% J_E = exp(-i*delta/2)*[ cos(beta)^2+exp(i*delta)*sin(beta)^2                                (1-exp(i*delta))*exp(-i*Delta)*sin(beta)*cos(beta);
%                        (1-exp(i*delta))*exp(i*Delta)*sin(beta)*cos(beta)                             sin(beta)^2+exp(i*delta)*cos(beta)^2]

A1 = [     cos(beta)         -sin(beta)*exp(-i*Delta);
       sin(beta)*exp(i*Delta)        cos(beta)        ];
   
B1 = [    exp(i*delta1/2)                                 0;
                 0                         exp(-i*delta1/2)     ];
   
C1 = [     cos(beta)         sin(beta)*exp(-i*Delta);
       -sin(beta)*exp(i*Delta)        cos(beta)       ];


J_E = A1*B1*C1;
 
%% 计算SLM组成的琼斯矩阵
Phi = delta1;

ss2 =  cos(2*w)*sin(2*alpha);
if ss2>=-0.0001 && ss2<= 0.0001
    ss2 = 0;
end

if ss2>=0 && alpha ~= -pi/2 
    theta1 = 1/2*acos(Sin(2,1));
else
    theta1 = -1/2*acos(Sin(2,1));
end

if alpha == -pi/2 || alpha == pi 
     symbol = 1;
else
    symbol =-1;
end


alpha = symbol*atan(Sin(4,1)/(Sin(3,1)+0.000001));

beta = atan(tan(Phi/2)*cos(2*theta1));

phi1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = beta-alpha;
phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = 2*atan(tan(2*theta1)*sin(beta));
phi3(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = beta+alpha;

J_S =1/2*[  (exp(i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2)+exp(-i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2))*exp(i*(phi1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})+phi3(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}))/2)           (exp(i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2)-exp(-i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2))*exp(i*(phi3(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})-phi1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}))/2); 
            (exp(i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2)-exp(-i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2))*exp(i*(phi1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})-phi3(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}))/2)          (exp(i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2)+exp(-i*phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/2))*exp(-i*(phi1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})+phi3(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}))/2)]; 
   
U=[1 0 0 1;
      1 0 0 -1;
      0 1 1 0;
      0 i -i 0];

Phi_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = U*kron(J_S,conj(J_S))*inv(U);      
        
Phi_matrix1{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = U*kron(J_E,conj(J_E))*inv(U); 

S_output{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = Phi_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}*S_input;
                
        else
        
            
        Final_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}  = [0;0;0;0];
        Final_matrix1{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = [0;0;0;0];
         Final_matrix2{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = [0;0;0;0];
        
        
        Phi_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}=[0;0;0;0];
        Phi_matrix1{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}=[0;0;0;0];
        S_output{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = [0;0;0;0];
        
        phi1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = 0;
        phi2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = 0;
        phi3(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = 0;
        
        end
    end
    
end


%% Output stokes
S_out = cell(Size,Size);
S0_out = zeros(Size,Size);
S1_out = zeros(Size,Size);
S2_out = zeros(Size,Size);
S3_out = zeros(Size,Size);

S_out1 = cell(Size,Size);
S0_out1 = zeros(Size,Size);
S1_out1 = zeros(Size,Size);
S2_out1 = zeros(Size,Size);
S3_out1 = zeros(Size,Size);

for n = 1:Size
    for m = 1:Size
        S_out{n,m}=Final_matrix{n,m}; 
        S0_out(n,m) = S_out{n,m}(1,1);
        S1_out(n,m) = S_out{n,m}(2,1);
        S2_out(n,m) = S_out{n,m}(3,1);
        S3_out(n,m) = S_out{n,m}(4,1);
        
        S_out1{n,m}=Final_matrix1{n,m}; 
        S0_out1(n,m) = S_out1{n,m}(1,1);
        S1_out1(n,m) = S_out1{n,m}(2,1);
        S2_out1(n,m) = S_out1{n,m}(3,1);
        S3_out1(n,m) = S_out1{n,m}(4,1);
    
    end
end



%% 画图
% figure(1);plot_ellipisoid(Final_matrix);
% figure(2);imagesc(theta);colorbar;colormap('jet');set(gca,'FontSize',45,'linewidth',1,'FontWeight','bold');
% figure(3);imagesc(delta);colorbar;colormap('jet');set(gca,'FontSize',45,'linewidth',1,'FontWeight','bold');

figure;

h1=subplot(4,3,1);
p1 = get(h1, 'pos');
p1(3) =0.1;p1(4)=0.15;
set(h1,'pos',p1);
plot_ellipisoid(Final_matrix);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Skyrmion-matrix');
axis equal;

h3=subplot(4,3,2);
p3 = get(h3, 'pos');
p3(3) =0.1;p3(4)=0.15;
set(h3, 'pos', p3);
imagesc(delta);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('delta')
axis equal;
xlim([0 size(delta,1)]);
ylim([0 size(delta,1)]); 


h2=subplot(4,3,3);
p2 = get(h2, 'pos');
p2(3) =0.1;p2(4)=0.15;
set(h2,'pos',p2);
imagesc(theta);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('theta')
axis equal;
xlim([0 size(theta,1)]);
ylim([0 size(theta,1)]);





%% 计算斯格明子数

[k,j]=size(S1_out);
sx=S1_out;
sy=S2_out;
sz=S3_out;


sizes=k;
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
        
       if  R_range(ii,jj) <= (sizes+1)/2 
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
       
       end
    end
end

% ztheta1 = mapminmax(ztheta, 0, 1);

ztheta1 = ztheta;

h4=subplot(4,3,4);
p4= get(h4, 'pos');
p4(3) =0.1;p4(4)=0.15;
set(h4, 'pos', p4);hold on;
axis equal;
xlim([0 Nseg]);
ylim([0 Nseg]);

for ii=1:Nseg
    for jj=1:Nseg
        
       if  R_range(ii,jj) <= (sizes+1)/2 
         s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);


%         if s3<0
%             
%             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(-s3))]);
%         else
%             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(-s3).^3)]);
%         end
%         
        
        if s3<0
            
            color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(s3).^3)]);
        else
            color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(s3))]);
        end
        
         plot(jj,ii,'.','Color',color,'MarkerSize',10);axis ij

       end
    end
end

set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colorbar;colormap('HSV');
set(gcf,'InvertHardCopy','off');title('Skyrmion-orientation')


% figure,imagesc(sy)
for ii=2:(length(sx)-1)
    for jj=2:(length(sx)-1)
        
        ev=[sx(ii,jj),sy(ii,jj),sz(ii,jj)];
        
        px=([sx(ii+1,jj),sy(ii+1,jj),sz(ii+1,jj)]-[sx(ii-1,jj),sy(ii-1,jj),sz(ii-1,jj)])/2;
        py=([sx(ii,jj+1),sy(ii,jj+1),sz(ii,jj+1)]-[sx(ii,jj-1),sy(ii,jj-1),sz(ii,jj-1)])/2;
        
%         
%         px=([sx(ii,jj),sy(ii,jj),sz(ii,jj)]-[sx(ii-1,jj),sy(ii-1,jj),sz(ii-1,jj)]);
%         py=([sx(ii,jj),sy(ii,jj),sz(ii,jj)]-[sx(ii,jj-1),sy(ii,jj-1),sz(ii,jj-1)]);
        
        evxy=cross(px,py);
        Ns(ii,jj)=dot(ev,evxy);
        
    end
end



h5=subplot(4,3,5);
p5= get(h5, 'pos');
p5(3) =0.1;p5(4)=0.15;
set(h5, 'pos', p5);hold on;
imagesc(Ns);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');
axis equal;
xlim([0 size(Ns,1)]);
ylim([0 size(Ns,1)]);

set(gcf,'InvertHardCopy','off');title('Skyrmion-density')

Skyrmion_Number=sum(sum(Ns))/4/pi

h6=subplot(4,3,6);
p6 = get(h6, 'pos');
p6(3) =0.1;p6(4)=0.15;
set(h6,'pos',p6);
plot_ellipisoid2(Final_matrix1);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Elliptical-retarder-axis');
axis equal;

% figure;
% imagesc(ztheta1);colorbar;colormap('HSV');

h7=subplot(4,3,7);
p7 = get(h7, 'pos');
p7(3) =0.1;p7(4)=0.15;
set(h7,'pos',p7);
imagesc(phi1);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Phi1');
axis equal;
xlim([0 size(phi1,1)]);
ylim([0 size(phi1,1)]);


h8=subplot(4,3,8);
p8 = get(h8, 'pos');
p8(3) =0.1;p8(4)=0.15;
set(h8,'pos',p8);
imagesc(phi2);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Phi2');
axis equal;
xlim([0 size(phi2,1)]);
ylim([0 size(phi2,1)]);


h9=subplot(4,3,9);
p9 = get(h9, 'pos');
p9(3) =0.1;p9(4)=0.15;
set(h9,'pos',p9);
imagesc(phi3);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Phi3');
axis equal;
xlim([0 size(phi3,1)]);
ylim([0 size(phi3,1)]);


%  将光场保存到当前路径当中
% save('Light_skyrmion.mat','Final_matrix');
m11=zeros(Size,Size);
m12=zeros(Size,Size);
m13=zeros(Size,Size);
m14=zeros(Size,Size);

m21=zeros(Size,Size);
m22=zeros(Size,Size);
m23=zeros(Size,Size);
m24=zeros(Size,Size);

m31=zeros(Size,Size);
m32=zeros(Size,Size);
m33=zeros(Size,Size);
m34=zeros(Size,Size);

m41=zeros(Size,Size);
m42=zeros(Size,Size);
m43=zeros(Size,Size);
m44=zeros(Size,Size);


for n = 1:Size
    for m = 1:Size        
        if  R_range(n,m) <= (Size+1)/2
        m11(n,m) = Phi_matrix{n,m}(1,1);  m12(n,m) = Phi_matrix{n,m}(1,2);  m13(n,m) = Phi_matrix{n,m}(1,3);  m14(n,m) = Phi_matrix{n,m}(1,4);
        m21(n,m) = Phi_matrix{n,m}(2,1);  m22(n,m) = Phi_matrix{n,m}(2,2);  m23(n,m) = Phi_matrix{n,m}(2,3);  m24(n,m) = Phi_matrix{n,m}(2,4);
        m31(n,m) = Phi_matrix{n,m}(3,1);  m32(n,m) = Phi_matrix{n,m}(3,2);  m33(n,m) = Phi_matrix{n,m}(3,3);  m34(n,m) = Phi_matrix{n,m}(3,4);
        m41(n,m) = Phi_matrix{n,m}(4,1);  m42(n,m) = Phi_matrix{n,m}(4,2);  m43(n,m) = Phi_matrix{n,m}(4,3);  m44(n,m) = Phi_matrix{n,m}(4,4);
        end
    end
end


Mueller_matrix1 = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)];
for n = 1:Size
    for m = 1:Size        
        if  R_range(n,m) <= (Size+1)/2
        m11(n,m) = Phi_matrix1{n,m}(1,1);  m12(n,m) = Phi_matrix1{n,m}(1,2);  m13(n,m) = Phi_matrix1{n,m}(1,3);  m14(n,m) = Phi_matrix1{n,m}(1,4);
        m21(n,m) = Phi_matrix1{n,m}(2,1);  m22(n,m) = Phi_matrix1{n,m}(2,2);  m23(n,m) = Phi_matrix1{n,m}(2,3);  m24(n,m) = Phi_matrix1{n,m}(2,4);
        m31(n,m) = Phi_matrix1{n,m}(3,1);  m32(n,m) = Phi_matrix1{n,m}(3,2);  m33(n,m) = Phi_matrix1{n,m}(3,3);  m34(n,m) = Phi_matrix1{n,m}(3,4);
        m41(n,m) = Phi_matrix1{n,m}(4,1);  m42(n,m) = Phi_matrix1{n,m}(4,2);  m43(n,m) = Phi_matrix1{n,m}(4,3);  m44(n,m) = Phi_matrix1{n,m}(4,4);
        end
    end
end


Mueller_matrix2 = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)]; 
               
               
h10=subplot(4,3,10);
p10= get(h10, 'pos');
p10(3) =0.1;p10(4)=0.15;
set(h10, 'pos', p10);hold on;
imagesc(Mueller_matrix1,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('SLM-MM');
axis equal;
xlim([0 size(Mueller_matrix1,1)]);
ylim([0 size(Mueller_matrix1,1)]); 

h11=subplot(4,3,11);
p11= get(h11, 'pos');
p11(3) =0.1;p11(4)=0.15;
set(h11, 'pos', p11);hold on;
imagesc(Mueller_matrix2,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('SLM-MM—Theory');
axis equal;
xlim([0 size(Mueller_matrix2,1)]);
ylim([0 size(Mueller_matrix2,1)]); 

h12=subplot(4,3,12);
p12 = get(h12, 'pos');
p12(3) =0.1;p12(4)=0.15;
set(h12,'pos',p12);
plot_ellipisoid(S_output);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Elliptical-retarder-axis-S-output');
axis equal;

% figure;
% plot_ellipisoid(Final_matrix1);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('sin1');
% figure;
% plot_ellipisoid(Final_matrix2);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('sin2');
% 
% figure;
% plot_ellipisoid(S_output);


save('Phi1.mat','phi1');
save('Phi2.mat','phi2');
save('Phi3.mat','phi3');


