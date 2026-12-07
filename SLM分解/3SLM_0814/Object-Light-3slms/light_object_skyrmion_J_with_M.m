close all;clc;clear

%% 参数输入
Size=101;% 矩阵大小

order = 3;% 设置方位角重复,m

R_order = 1;% 半径方向重复,p

Rotate_phi= 0 /180*pi;% 设置旋转角，顺时针方向，整体旋转, y

%% 入射stokes光场设置
kai=pi/2;%(正负——右左旋圆)

psai=0*pi/2;%（这个不用改）

% 旋转轴
ux=1;
uy=0;
uz=0;

Rotate_Axis =[ux,uy,uz];

% 绕轴旋转度数/两者变化一致的时候，产生斯格明子的 pattern
% 假设他们的标准pattern都是有个标准的模式，这个模式是我们设置的，设置不同旋转的得到的pattern也不

Rotate_theta = 0 /180*pi;% 控制轴的球旋转，逆时针


% 设置沿着半径方向，球order的增加，往圆心方向加为0，往圆外方向增加设置为1
% （note:当设置往圆心加的时候，中心是蓝色开始，往圆外加的时候，中心点是红色）
Beta_Angle=1;

%% 对中心点进行反转（可选择1或者-1），默认1
center_up=1;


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
%     end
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
Object_matrix = cell(Size,Size);%缪勒矩阵
Object_Jm = cell(Size,Size);%琼斯矩阵

Final_matrix_J2M =cell(Size,Size);

J_axis=cell(Size,Size);%琼斯矩阵的轴

%%J to M的转换

U=[1  0  0   1;
   1  0  0  -1;
   0  1  1   0;
   0  i -i   0];

sigama1 =[1 0;0 -1];
sigama2 =[0 1 ;1 0];
sigama3 =[0 i;-i 0];

theta=zeros(Size,Size);
delta=zeros(Size,Size);

theta1=zeros(Size,Size);
delta1=zeros(Size,Size);

theta2=zeros(Size,Size);
delta2=zeros(Size,Size);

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
        
        %记录中心位置
        if  R_range(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) <= 0.1
            center = P_pre;
        end

        % 光的斯格明子缪勒矩阵 快轴方向
        theta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = (atan2(P_pre(2),P_pre(1)))/pi*180; %快轴        
       
        
        % 光的斯格明子缪勒矩阵 相位延迟
        delta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = pi/2-(acos(P_pre(3)));
%      


        S_skyrmion=[1;
           P_pre(1);
           P_pre(2);
           P_pre(3)];
       
        
        theta1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = (theta(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})/180*pi-pi/2)/2;
        theta_temp=theta1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2});
        
      
        
        if theta_temp >pi/2
            theta_temp = theta_temp -pi;
        elseif theta_temp<-pi/2
            theta_temp=theta_temp+pi;
        end
        
        theta2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = theta_temp;
  
        
        theta1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})=theta_temp/pi*180;
        
        if kai==pi/2
        delta1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = acos(P_pre(3)) ;%
        elseif kai==-pi/2
        delta1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = acos(P_pre(3))+pi ;%
        end   
        
        delta2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})=delta1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2});     
       
        delta_temp=delta1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2});
%   
          A1=[1    0                 0      0;
              0  cos(2*theta_temp) -sin(2*theta_temp) 0; 
              0  sin(2*theta_temp) cos(2*theta_temp)  0;
              0    0                 0      1];
          
          B1=[1    0      0          0       ;
              0    1      0         0       ;
              0    0   cos(delta_temp)  sin(delta_temp);
              0    0  -sin(delta_temp)  cos(delta_temp)];
          
          C1=[1    0                 0      0;
              0 cos(2*theta_temp)   sin(2*theta_temp) 0;
              0 -sin(2*theta_temp)  cos(2*theta_temp) 0;
              0    0                 0      1];      
          
        M_LR=(A1*B1*C1);
        
         
        % 物的斯格明子缪勒矩阵
        Object_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = M_LR;
       
       
        Final_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = S_skyrmion;
        
        % 物的斯格明子琼斯矩阵
        
%       使用meller2jones来实现mueller转jones，需加上绝对相位
         Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} =exp(i*delta_temp/2)*mueller2jones(M_LR);
         
         %琼斯转mueller
%          Final_matrix_J2M{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = jones2mueller(Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}});
         
         Final_matrix_J2M{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} =U*kron((Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}),conj(Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}))*inv(U);
%                
        else
            
        
        
        Object_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}=[1 0 0 0;0 1 0 0; 0 0 1 0; 0 0 0 1];
 
        
        

        end
    end
    
end

for theta_i = 1:N_theta
    
    for j=1:length(R_all_sort{1,theta_i})
       
        if  R_range(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) > (Size+1)/2 
        
            if kai==pi/2
            delta2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = acos(-center(3)) ;%
            elseif kai==-pi/2
            delta2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = (acos(-center(3))+pi) ;%
            end   
            
            theta2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = ((atan2(-center(2),-center(1)))-pi/2)/2;
            
           theta_temp= theta2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) ;
           delta_temp=delta2(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}); 
            
           A1=[1    0                 0      0;
              0  cos(2*theta_temp) -sin(2*theta_temp) 0; 
              0  sin(2*theta_temp) cos(2*theta_temp)  0;
              0    0                 0      1];
          
          B1=[1    0      0          0       ;
              0    1      0         0       ;
              0    0   cos(delta_temp)  sin(delta_temp);
              0    0  -sin(delta_temp)  cos(delta_temp)];
          
          C1=[1    0                 0      0;
              0 cos(2*theta_temp)   sin(2*theta_temp) 0;
              0 -sin(2*theta_temp)  cos(2*theta_temp) 0;
              0    0                 0      1];      
          
        M_LR=(A1*B1*C1);
        
         
        % 物的斯格明子缪勒矩阵
        Object_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = M_LR;
            
        Final_matrix{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}  =[1;-center(1);-center(2);-center(3)];
        
        Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} =exp(i*delta_temp/2)*mueller2jones(M_LR);
         
        %琼斯转mueller
        
        
%         Final_matrix_J2M{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} = jones2mueller(Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}});
        Final_matrix_J2M{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}} =U*kron((Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}),conj(Object_Jm{R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}}))*inv(U);

        end
    end
end
        

%% 画穆勒矩阵

M_11=zeros(Size,Size);
M_12=zeros(Size,Size);
M_13=zeros(Size,Size);
M_14=zeros(Size,Size);

M_21=zeros(Size,Size);
M_22=zeros(Size,Size);
M_23=zeros(Size,Size);
M_24=zeros(Size,Size);

M_31=zeros(Size,Size);
M_32=zeros(Size,Size);
M_33=zeros(Size,Size);
M_34=zeros(Size,Size);

M_41=zeros(Size,Size);
M_42=zeros(Size,Size);
M_43=zeros(Size,Size);
M_44=zeros(Size,Size);


for n = 1:Size
    for m = 1:Size        

        M_11(n,m) = Object_matrix{n,m}(1,1);  M_12(n,m) = Object_matrix{n,m}(1,2);  M_13(n,m) = Object_matrix{n,m}(1,3);  M_14(n,m) = Object_matrix{n,m}(1,4);
        M_21(n,m) = Object_matrix{n,m}(2,1);  M_22(n,m) = Object_matrix{n,m}(2,2);  M_23(n,m) = Object_matrix{n,m}(2,3);  M_24(n,m) = Object_matrix{n,m}(2,4);
        M_31(n,m) = Object_matrix{n,m}(3,1);  M_32(n,m) = Object_matrix{n,m}(3,2);  M_33(n,m) = Object_matrix{n,m}(3,3);  M_34(n,m) = Object_matrix{n,m}(3,4);
        M_41(n,m) = Object_matrix{n,m}(4,1);  M_42(n,m) = Object_matrix{n,m}(4,2);  M_43(n,m) = Object_matrix{n,m}(4,3);  M_44(n,m) = Object_matrix{n,m}(4,4);

    end
end


Mueller_matrix= [ (M_11) (M_12) (M_13) (M_14);
                   (M_21) (M_22) (M_23) (M_24);
                   (M_31) (M_32) (M_33) (M_34);
                   (M_41) (M_42) (M_43) (M_44)];

% figure;
% imagesc(Mueller_matrix);title('(Mueller-matrix-original)');colorbar;colormap('jet');
% % 重建的Mueller
%% 画穆勒矩阵

M_from_J11=zeros(Size,Size);
M_from_J12=zeros(Size,Size);
M_from_J13=zeros(Size,Size);
M_from_J14=zeros(Size,Size);

M_from_J21=zeros(Size,Size);
M_from_J22=zeros(Size,Size);
M_from_J23=zeros(Size,Size);
M_from_J24=zeros(Size,Size);

M_from_J31=zeros(Size,Size);
M_from_J32=zeros(Size,Size);
M_from_J33=zeros(Size,Size);
M_from_J34=zeros(Size,Size);

M_from_J41=zeros(Size,Size);
M_from_J42=zeros(Size,Size);
M_from_J43=zeros(Size,Size);
M_from_J44=zeros(Size,Size);


for n = 1:Size
    for m = 1:Size        

        M_from_J11(n,m) = Final_matrix_J2M{n,m}(1,1);  M_from_J12(n,m) = Final_matrix_J2M{n,m}(1,2);  M_from_J13(n,m) = Final_matrix_J2M{n,m}(1,3);  M_from_J14(n,m) = Final_matrix_J2M{n,m}(1,4);
        M_from_J21(n,m) = Final_matrix_J2M{n,m}(2,1);  M_from_J22(n,m) = Final_matrix_J2M{n,m}(2,2);  M_from_J23(n,m) = Final_matrix_J2M{n,m}(2,3);  M_from_J24(n,m) = Final_matrix_J2M{n,m}(2,4);
        M_from_J31(n,m) = Final_matrix_J2M{n,m}(3,1);  M_from_J32(n,m) = Final_matrix_J2M{n,m}(3,2);  M_from_J33(n,m) = Final_matrix_J2M{n,m}(3,3);  M_from_J34(n,m) = Final_matrix_J2M{n,m}(3,4);
        M_from_J41(n,m) = Final_matrix_J2M{n,m}(4,1);  M_from_J42(n,m) = Final_matrix_J2M{n,m}(4,2);  M_from_J43(n,m) = Final_matrix_J2M{n,m}(4,3);  M_from_J44(n,m) = Final_matrix_J2M{n,m}(4,4);

    end
end


Mueller_matrix_FromJ = [ (M_from_J11) (M_from_J12) (M_from_J13) (M_from_J14);
                   (M_from_J21) (M_from_J22) (M_from_J23) (M_from_J24);
                   (M_from_J31) (M_from_J32) (M_from_J33) (M_from_J34);
                   (M_from_J41) (M_from_J42) (M_from_J43) (M_from_J44)];

% figure;
% imagesc(Mueller_matrix_FromJ);title('Mueller-matrix-FromJ');colorbar;colormap('jet');
               



               
%% 画琼斯矩阵
J_11=zeros(Size,Size);
J_12=zeros(Size,Size);
J_21=zeros(Size,Size);
J_22=zeros(Size,Size);

J_11_real=zeros(Size,Size);
J_12_real=zeros(Size,Size);
J_21_real=zeros(Size,Size);
J_22_real=zeros(Size,Size);

J_11_imag=zeros(Size,Size);
J_12_imag=zeros(Size,Size);
J_21_imag=zeros(Size,Size);
J_22_imag=zeros(Size,Size);

for n = 1:Size
    for m = 1:Size        
 
        J_11(n,m) = Object_Jm{n,m}(1,1);  J_12(n,m) = Object_Jm{n,m}(1,2);  
        J_21(n,m) = Object_Jm{n,m}(2,1);  J_22(n,m) = Object_Jm{n,m}(2,2);

    end
end

Jones_matrix_real = [ real(J_11) real(J_12); real(J_21) real(J_22)];
                  
Jones_matrix_imag = [ imag(J_11) imag(J_12); imag(J_21) imag(J_22)];
       
               
%% 物的斯格明子缪勒矩阵
M =  Object_matrix;


%% Input stokes 输入斯托克斯矢量场 初始化

sizes=Size;

S_in_Object = [1;
        cos(kai)*cos(psai);
        cos(kai)*sin(psai);
        sin(kai)]


S0_in_Object=S_in_Object(1,1)*ones(sizes,sizes).*M_11;

S1_in_Object=S_in_Object(2,1)*ones(sizes,sizes).*M_11;

S2_in_Object=S_in_Object(3,1)*ones(sizes,sizes).*M_11;

S3_in_Object=S_in_Object(4,1)*ones(sizes,sizes).*M_11;

%% 将四张光强图组合在一起

S_in_Object = cell(sizes,sizes);

for n = 1:sizes
    for m = 1:sizes

            S_in_Object{n,m} =[S0_in_Object(n,m);S1_in_Object(n,m);S2_in_Object(n,m);S3_in_Object(n,m)]; 
        
    end
end


%% Output stokes
S_out_Object = cell(sizes,sizes);
S0_out_Object = zeros(sizes,sizes);
S1_out_Object = zeros(sizes,sizes);
S2_out_Object = zeros(sizes,sizes);
S3_out_Object = zeros(sizes,sizes);

for n = 1:sizes
    for m = 1:sizes
        S_out_Object{n,m}=M{n,m}*S_in_Object{n,m}; 
        S0_out_Object(n,m) = S_out_Object{n,m}(1,1);
        S1_out_Object(n,m) = S_out_Object{n,m}(2,1);
        S2_out_Object(n,m) = S_out_Object{n,m}(3,1);
        S3_out_Object(n,m) = S_out_Object{n,m}(4,1);
    
    end
end


%% Output stokes
S_out = cell(Size,Size);
S0_out = zeros(Size,Size);
S1_out = zeros(Size,Size);
S2_out = zeros(Size,Size);
S3_out = zeros(Size,Size);

for n = 1:Size
    for m = 1:Size
        S_out{n,m}=Final_matrix{n,m}; 
        S0_out(n,m) = S_out{n,m}(1,1);
        S1_out(n,m) = S_out{n,m}(2,1);
        S2_out(n,m) = S_out{n,m}(3,1);
        S3_out(n,m) = S_out{n,m}(4,1);
    
    end
end



%% 画图

% figure;
% 
% h1=subplot(3,3,1);
% p1 = get(h1, 'pos');
% p1(3) =0.15;p1(4)=0.2;
% set(h1,'pos',p1);
% 
% scale1 = 0.04;
% gap1 = 0.1;
% fill1=1;
% plot_ellipisoid(Final_matrix,scale1,gap1,fill1);
% 
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Skyrmion-matrix');
% 
% h3=subplot(3,3,2);
% p3 = get(h3, 'pos');
% p3(3) =0.15;p3(4)=0.2;
% set(h3, 'pos', p3);
% imagesc(delta);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('skyrmion-delta')
% axis equal;
% xlim([0 size(delta,1)]);
% ylim([0 size(delta,1)]); 
% 
% 
% h2=subplot(3,3,3);
% p2 = get(h2, 'pos');
% p2(3) =0.15;p2(4)=0.2;
% set(h2,'pos',p2);
% imagesc(theta);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('skyrmion-theta')
% axis equal;
% xlim([0 size(theta,1)]);
% ylim([0 size(theta,1)]);





%% 计算斯格明子数

% [k,j]=size(S1_out);
% sx=S1_out;
% sy=S2_out;
% sz=S3_out;
% 
% sizes=k;
% R_range=zeros(sizes,sizes);
% 
% for i=1:sizes
%     for j=1:sizes
%         R_range(i,j) = sqrt((i-ceil((sizes+1)/2))^2+(j-ceil((sizes+1)/2))^2);%存储半径
%     end
% end
% 
% Nseg=length(sx);
% 
% h4=subplot(3,3,4);
% p4= get(h4, 'pos');
% p4(3) =0.15;p4(4)=0.2;
% set(h4, 'pos', p4);hold on;
% axis equal;
% xlim([0 Nseg]);
% ylim([0 Nseg]);
% 
% 
% for ii=1:Nseg
%     for jj=1:Nseg
%         
%        if  R_range(ii,jj) <= (sizes+1)/2 
%        s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);
%         
%        azim=atan2(s2,s1);
%         
%        azim=azim/(2*pi);
% 
%         if s3<0
%             
%             color=hsl2rgb([azim 1 (0.5+0.5*(s3).^3)]);
%         else
%             color=hsl2rgb([azim 1 (0.5+0.5*(s3))]);
%         end
%         
%          plot(jj,ii,'.','Color',color,'MarkerSize',10);axis ij
%          
%        end
%     end
% end
% % 
% colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');
% set(gcf,'InvertHardCopy','off');title('Skyrmion-orientation')

% figure,imagesc(sy)
% for ii=2:(length(sx)-1)
%     for jj=2:(length(sx)-1)
%         ev=[sx(ii,jj),sy(ii,jj),sz(ii,jj)];
%         px=([sx(ii+1,jj),sy(ii+1,jj),sz(ii+1,jj)]-[sx(ii-1,jj),sy(ii-1,jj),sz(ii-1,jj)])/2;
%         py=([sx(ii,jj+1),sy(ii,jj+1),sz(ii,jj+1)]-[sx(ii,jj-1),sy(ii,jj-1),sz(ii,jj-1)])/2;
%         evxy=cross(px,py);
%         Ns(ii,jj)=dot(ev,evxy);
%     end
% end
% 
% h5=subplot(3,3,5);
% p5= get(h5, 'pos');
% p5(3) =0.15;p5(4)=0.2;
% set(h5, 'pos', p5);hold on;
% imagesc(Ns);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');
% axis equal;
% xlim([0 size(Ns,1)]);
% ylim([0 size(Ns,1)]);
% 
% set(gcf,'InvertHardCopy','off');title('Skyrmion-density')
% 
% %% 根据设计物参数的偏振光场
% 
% h6=subplot(3,3,6);
% p6= get(h6, 'pos');
% p6(3) =0.15;p6(4)=0.2;
% set(h6, 'pos', p6);hold on;
% scale2=0.04;
% gap2=0.1;
% plot_ellipisoid(S_out_Object,scale2,gap2,fill1);
% 
% 
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('S-out-Object');
% 
% 
% h7=subplot(3,3,7);
% p7= get(h7, 'pos');
% p7(3) =0.15;p7(4)=0.2;
% set(h7, 'pos', p7);hold on;
% imagesc(Mueller_matrix);colorbar;colormap('jet');;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('MM-Object');
% axis equal;
% xlim([0 size(Mueller_matrix,1)]);
% ylim([0 size(Mueller_matrix,1)]); 
% 
% 
% h8=subplot(3,3,8);
% p8 = get(h8, 'pos');
% p8(3) =0.15;p8(4)=0.2;
% set(h8, 'pos', p8);
% imagesc(delta1);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('MM-delta')
% axis equal;
% xlim([0 size(delta1,1)]);
% ylim([0 size(delta1,1)]); 
% 
% 
% h9=subplot(3,3,9);
% p9 = get(h9, 'pos');
% p9(3) =0.15;p9(4)=0.2;
% set(h9,'pos',p9);
% imagesc(theta1);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('MM-theta')
% axis equal;
% xlim([0 size(theta1,1)]);
% ylim([0 size(theta1,1)]);


% Skyrmion_Numbe=sum(sum(Ns))/4/pi

% figure;
% 
% h1=subplot(3,3,1);
% p1 = get(h1, 'pos');
% p1(3) =0.15;p1(4)=0.2;
% set(h1,'pos',p1);
% imagesc(Jones_matrix_real);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Jones-matrix-real');
% axis equal;
% xlim([0 size(Jones_matrix_real,1)]);
% ylim([0 size(Jones_matrix_real,1)]);
% 
% h2=subplot(3,3,2);
% p2 = get(h2, 'pos');
% p2(3) =0.15;p2(4)=0.2;
% set(h2,'pos',p2);
% imagesc(Jones_matrix_imag);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Jones-matrix-imag')
% axis equal;
% xlim([0 size(Jones_matrix_imag,1)]);
% ylim([0 size(Jones_matrix_imag,1)]);

% 
%  将光场保存到当前路径当中
% save('Light_skyrmion.mat','Final_matrix');

save('LSkyrMue_delta.mat','delta2');
save('LSkyrMue_theta.mat','theta2');

% figure(3);
% h4=subplot(3,3,4);
% p4= get(h4, 'pos');
% p4(3) =0.45;p4(4)=0.45;
% set(h4, 'pos', p4);hold on;
% axis equal;
% xlim([0 Nseg]);
% ylim([0 Nseg]);
% 
% 
% for ii=1:Nseg
%     for jj=1:Nseg
%         
%        if  R_range(ii,jj) <= (sizes+1)/2 
%        s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);
%         
%        azim=atan2(s2,s1);
%         
%        azim=azim/(2*pi);
% 
%         if s3<0
%             
%             color=hsl2rgb([azim 1 (0.5+0.5*(s3).^3)]);
%         else
%             color=hsl2rgb([azim 1 (0.5+0.5*(s3))]);
%         end
%         
%          plot(jj,ii,'.','Color',color,'MarkerSize',10);axis ij
%          
%        end
%     end
% end
% % 
% 
% set(gcf,'InvertHardCopy','off');axis off