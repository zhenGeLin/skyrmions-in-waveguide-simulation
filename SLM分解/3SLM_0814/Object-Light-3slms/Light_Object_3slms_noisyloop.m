close all;
clc;clear
tic;

%% 命名选择（Lattice or Bags）！！————涉及数据保存！！

name=1;%% 1为Lattice，2为Bags，3为光场,4为核1的linear retarder

if name == 1
    Name = "Lattice";
elseif name == 2 
    Name = 'Bags';
elseif name == 3
    Name = 'Light';
elseif name == 4
    Name = 'Linear-Retarder';
end
%% 光场或物场选择
if name == 1 
   Object_skyrmion=1;
   Light_skyrmion=0;
elseif name == 2 
   Object_skyrmion=1;
   Light_skyrmion=0;
elseif name == 3
   Object_skyrmion=0;
   Light_skyrmion=1;
elseif name == 4 
   Object_skyrmion=1;
   Light_skyrmion=0;
end

%% 注意修改导入数据路径
if Light_skyrmion==1
%% 导入光场axis和retardance，我的光场程序导出
load('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\3SLM_0814\Object-Light-3slms\LSkyrMue_theta.mat');
load('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\3SLM_0814\Object-Light-3slms\LSkyrMue_delta.mat');
delta_=delta2;
theta_=theta2;
% delta_=delta_/180*pi;%%
% theta_=theta_/180*pi;
 Retardance_distri=0;
 constant_delta = delta_;
% 轴stokes形式表示
Size=size(theta_,1);
S_axis= cell(Size,Size);

for ii = 1:Size
    for jj = 1:Size
        S_axis{ii,jj}=[1;cos(2*theta_(ii,jj));sin(2*theta_(ii,jj));0];
    end
end

Stokes = zeros(3,Size,Size);

for ii = 1:Size
    
    for jj = 1:Size
        Stokes(1,ii,jj)=S_axis{ii,jj}(2,1);
        Stokes(2,ii,jj)=S_axis{ii,jj}(3,1);
        Stokes(3,ii,jj)=S_axis{ii,jj}(4,1);
    end
end

elseif Object_skyrmion == 1
    
    %% loading the skyrmion，zipei程序导出
    load('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\Skyrmion.mat'); 
    %% 加载Object——retardance导出的相位，size大小注意和zipei导出的一致
    load('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\Retardance.mat'); 
    
 

    Retardance_distri=0; %% 重点！！ 0为设置retardance为常数，1为66行导入的retardance分布
    
    if name == 4
        
        theta_=theta_/180*pi;
        Size=size(theta_,1);
        S_axis= cell(Size,Size);

        for ii = 1:Size
            for jj = 1:Size
                S_axis{ii,jj}=[1;cos(2*theta_(ii,jj));sin(2*theta_(ii,jj));0];
            end
        end

        Stokes = zeros(3,Size,Size);

        for ii = 1:Size
            for jj = 1:Size
                Stokes(1,ii,jj)=S_axis{ii,jj}(2,1);
                Stokes(2,ii,jj)=S_axis{ii,jj}(3,1);
                Stokes(3,ii,jj)=S_axis{ii,jj}(4,1);
            end
        end
    end
    
    
    [~,Width,~] = size(Stokes);
    
    
    if Retardance_distri == 0
    delta_=1*pi/2*ones(Width,Width); %3*pi/2
    constant_delta = delta_; %这里设置值
    
    elseif Retardance_distri == 1
    
    if name == 4
       % delta_=0.99*delta_/180*pi;

        variable_delta = delta_; % linear retarder
    else
    
        variable_delta = delta_m; %轴向变化
%       variable_delta = delta_p; %径向变化
    end
    
    delta_=variable_delta;
    end

end



%% Phi offset （phi保存后的offset）

Phi1_offset= 0.0*pi;
Phi2_offset= 0.0*pi;
Phi3_offset= 0.0*pi;

%% phi offset （phi模拟中的offset）

phi1_offset= 0.0*pi;
phi2_offset= 0.0*pi;
phi3_offset= 0.0*pi;  %1.9*pi


%% Convert the 3 dimensions stokes to 4 dimensions stoke

[~,SLM_Width,~] = size(Stokes);
Size=SLM_Width;

Skymion = cell(SLM_Width,SLM_Width);
tt=zeros(4,1);
for ii = 1:SLM_Width
    
    for jj = 1:SLM_Width
        tt = [1;Stokes(:,ii,jj)];
     
%         tt(2,1)=roundn(tt(2,1),-1);
%         tt(3,1)=roundn(tt(3,1),-1);
%         tt(4,1)=roundn(tt(4,1),-1);
        Skymion{ii,jj}=tt;
%           Skymion{ii,jj}= [1;Stokes(:,ii,jj)];
        
    end
end



%% 反转列
if Object_skyrmion==1 && name~=4
   Skymion=flip(Skymion,2);
end

% test example
% figure;
% scale1 = 0.015;
% gap1 = 0.03;
% fill1=1;
% plot_ellipisoid(Skymion,scale1,gap1,fill1);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Skymion-' + string(Name));
% axis equal;

% figure;
% imagesc(delta_);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Retardance');
% axis equal;
% 
% figure;
% imagesc(delta_);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Retardance');
% axis equal;
% hold on;
% scale1 = 0.003;
% gap1 = 0.01;
% fill1=1;
% plot_ellipisoid(Skymion,scale1,gap1,fill1);set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Skymion-' + string(Name));
% axis equal;



%% 设置入射光
kai_temp=  pi/2;
psai_temp= 0;

 S_input = [1;
     cos(kai_temp)*cos(psai_temp);
     cos(kai_temp)*sin(psai_temp);
     sin(kai_temp)];
 
S_output = cell(Size,Size);



%% 初始化存储单元

Final_matrix = cell(Size,Size);
Final_matrix1 = cell(Size,Size);
Final_matrix2 = cell(Size,Size);
Final_matrix3 = cell(Size,Size);
Final_matrix4 = cell(Size,Size);


theta=zeros(Size,Size);
delta=zeros(Size,Size);
%% slm-su2的相位延迟
phi1=zeros(Size,Size);
phi2=zeros(Size,Size);
phi3=zeros(Size,Size);
phi123=zeros(Size,Size);
%绘图用
phi1jet=zeros(Size,Size);
phi2jet=zeros(Size,Size);
phi3jet=zeros(Size,Size);
phi123jet=zeros(Size,Size);


%% slm - dynamic_phase （dp）
slm1_dp=zeros(Size,Size);
slm2_dp=zeros(Size,Size);
slm3_dp=zeros(Size,Size);
slm123_dp=zeros(Size,Size);

%% slm的琼斯矩阵
slm1_mm=cell(Size,Size);
slm2_mm=cell(Size,Size);
slm3_mm=cell(Size,Size);

slm123_mm_sim = cell(Size,Size);
slm123_mm_theory = cell(Size,Size);
%利用小雅的jones2matrix
slm123_mm_sim2 = cell(Size,Size);


%% slm的穆勒矩阵
slm1_J=cell(Size,Size);
slm2_J=cell(Size,Size);
slm3_J=cell(Size,Size);

J_SLM1=cell(Size,Size);
J_SLM2=cell(Size,Size);
J_SLM3=cell(Size,Size);


slm123_J_sim=cell(Size,Size);
slm123_J_theory = cell(Size,Size);

%依次加上波片
slm123_J_sim_HWP0=cell(Size,Size);
slm123_J_sim_HWP1=cell(Size,Size);
slm123_J_sim_HWP12=cell(Size,Size);
slm123_J_sim_HWP123=cell(Size,Size);
slm123_J_sim_HWP1234=cell(Size,Size);

%波片16种组合情况
J_S4_1_M = cell(Size,Size);
J_S4_2_M = cell(Size,Size);
J_S4_3_M = cell(Size,Size);
J_S4_4_M = cell(Size,Size);
J_S4_5_M = cell(Size,Size);
J_S4_6_M = cell(Size,Size);
J_S4_7_M = cell(Size,Size);
J_S4_8_M = cell(Size,Size);
J_S4_9_M = cell(Size,Size);
J_S4_10_M = cell(Size,Size);
J_S4_11_M = cell(Size,Size);
J_S4_12_M = cell(Size,Size);
J_S4_13_M = cell(Size,Size);
J_S4_14_M = cell(Size,Size);
J_S4_15_M = cell(Size,Size);
J_S4_16_M = cell(Size,Size);

%% Jones2MM转换矩阵      
U=[1 0 0 1;
      1 0 0 -1;
      0 1 1 0;
      0 i -i 0];
  

parfor ii = 1:SLM_Width
    
    for jj=1:SLM_Width
        
        %% 将光场的斯托克斯矢量分布转换为相应的参数，用以后面求解对应的琼斯矢量
        Final_matrix{ii,jj} = Skymion{ii,jj};
        
        w=1/2*asin(Skymion{ii,jj}(4,1));
        alpha=1/2*atan2(Skymion{ii,jj}(3,1),Skymion{ii,jj}(2,1));
        
        Sin=[1;
        cos(2*w)*cos(2*alpha);
        cos(2*w)*sin(2*alpha);
        sin(2*w)];
    
       %% 光场斯托克斯矢量分解成相应参数，构建的stokes作为elliptical retarder的axis
        Final_matrix1{ii,jj}= Sin;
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

%% 测试stoke转jones，再次转回stokes的时候是否一致
alpha2=1/2*atan(tan(2*beta)*cos(Delta));

w2=1/2*asin(sin(2*beta)*sin(Delta));

Sin2=[1;
    cos(2*w2)*cos(2*alpha2);
    cos(2*w2)*sin(2*alpha2);
    sin(2*w2)];

%% 光场的斯托克斯矢量转换为对应的琼斯矢量
J_in=[cos(beta);sin(beta)*exp(i*Delta)];

sigama1 =[1 0;0 -1];
sigama2 =[0 1 ;1 0];
sigama3 =[0 -i;i 0];

S_in3= [1; J_in'*sigama1*J_in;J_in'*sigama2*J_in;J_in'*sigama3*J_in];

%% 由光场的斯格明子转成jones后，再次恢复的stokes与光场斯格明子的最终的对比。
Final_matrix2{ii,jj} = S_in3;


%% 理论上3个slm组成的对应的 Elliptical retarder 的琼斯矩阵
%% 设置理论上3个slm组成的对应的 Elliptical retarder 的琼斯矩阵的相位延迟分布
if Retardance_distri == 0
    if constant_delta(ii,jj) >0 
    phi123(ii,jj) = constant_delta(ii,jj);
    else
    phi123(ii,jj) = constant_delta(ii,jj) + 2*pi;
    end
    delta1=phi123(ii,jj);

elseif Retardance_distri == 1
    
    if variable_delta(ii,jj)>0
    phi123(ii,jj)=variable_delta(ii,jj);
    else
    phi123(ii,jj) = variable_delta(ii,jj)+ 2*pi;
    end    
    delta1=phi123(ii,jj);
    
end

%画图用
if Retardance_distri == 0

    phi123jet(ii,jj) = constant_delta(ii,jj);

elseif Retardance_distri == 1

    phi123jet(ii,jj)=variable_delta(ii,jj);
    
end

Final_matrix3{ii,jj} = S_in3;
%% 利用轴和相位延迟构造mm
if Retardance_distri == 0
delta1=constant_delta(ii,jj);
elseif Retardance_distri == 1
delta1=variable_delta(ii,jj);
end


Final_matrix4{ii,jj}=[1                   0                                                                    0                                       0;
                      0        S_in3(2,1)^2*(1-cos(delta1))+cos(delta1)                  S_in3(2,1)*S_in3(3,1)*(1-cos(delta1))+S_in3(4,1)*sin(delta1)  S_in3(2,1)*S_in3(4,1)*(1-cos(delta1))-S_in3(3,1)*sin(delta1);
                      0  S_in3(2,1)*S_in3(3,1)*(1-cos(delta1))-S_in3(4,1)*sin(delta1)           S_in3(3,1)^2*(1-cos(delta1))+cos(delta1)               S_in3(3,1)*S_in3(4,1)*(1-cos(delta1))+S_in3(2,1)*sin(delta1);
                      0  S_in3(2,1)*S_in3(4,1)*(1-cos(delta1))+S_in3(3,1)*sin(delta1)   S_in3(3,1)*S_in3(4,1)*(1-cos(delta1))-S_in3(2,1)*sin(delta1)         S_in3(4,1)^2*(1-cos(delta1))+cos(delta1) ];



%% 构造理论elliptical retarder jones matrix
%快慢轴延迟各一半
% J_E = exp(-i*delta/2)*[ cos(beta)^2+exp(i*delta)*sin(beta)^2                                (1-exp(i*delta))*exp(-i*Delta)*sin(beta)*cos(beta);
%                        (1-exp(i*delta))*exp(i*Delta)*sin(beta)*cos(beta)                             sin(beta)^2+exp(i*delta)*cos(beta)^2]


A1 = [     cos(beta)         -sin(beta)*exp(-i*Delta);
       sin(beta)*exp(i*Delta)        cos(beta)        ];
   
B1 = [    exp(i*delta1/2)                                 0;
                 0                         exp(-i*delta1/2)     ];
   
C1 = [     cos(beta)         sin(beta)*exp(-i*Delta);
       -sin(beta)*exp(i*Delta)        cos(beta)       ];


J_E = exp(i*delta1/2)*A1*B1*C1;% 理论构造的elliptical retarder的jones matrix值
 
%% 计算3个SLM中对应的参数设置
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

%% SLM的SU2里的相位延迟 - phi1,phi2,phi3
%绘图用
phi1jet(ii,jj) = beta-alpha;
phi2jet(ii,jj) = 2*atan(tan(2*theta1)*sin(beta));
phi3jet(ii,jj) = beta+alpha;

%模拟的SLM1后加镜子

%计算 phi-pi的情况
if (beta-alpha) + phi1_offset >0
    phi1(ii,jj) = (beta-alpha) + phi1_offset;
    if phi1(ii,jj)>2*pi
        phi1(ii,jj)=phi1(ii,jj)-2*pi
    end
else
    phi1(ii,jj) = (beta-alpha) + phi1_offset +2*pi;
end


if (2*atan(tan(2*theta1)*sin(beta))) + phi2_offset >0
    
    phi2(ii,jj) = 2*atan(tan(2*theta1)*sin(beta))+ phi2_offset;
    
    if phi2(ii,jj)>2*pi
        phi2(ii,jj)=phi2(ii,jj)-2*pi;
    end
else
    phi2(ii,jj) = 2*atan(tan(2*theta1)*sin(beta))+ phi2_offset+2*pi;
end


if (beta+alpha) + phi3_offset >0
    phi3(ii,jj) = (beta+alpha)+ phi3_offset;
    
    if phi3(ii,jj)>2*pi
        phi3(ii,jj)=phi3(ii,jj)-2*pi;
    end
    
else 
    phi3(ii,jj) = (beta+alpha)+ phi3_offset +2*pi;
end



%% SLM的的dynamic phase - (dp)
slm1_dp(ii,jj) =1/2*phi1(ii,jj) ;
slm2_dp(ii,jj) =1/2*phi2(ii,jj) ;
slm3_dp(ii,jj) =1/2*phi3(ii,jj) ;

%% 3个slm分别对应的jones （该形式已包含绝对相位）
slm1_J{ii,jj}=[exp(1i*phi1(ii,jj)) 0; 0 1];
%% 2半波片 + 水平放置slm2 + 2半波片
%% Jones matrix of half wave plate oriented at 0 degress
%J_HW = i*[cos(theta) sin(theta);
%          sin(theta) -cos(theta)];%该形式只表达了半波片的偏振影响即SU2部分，需加上动态相位的话，在前面加上exp(i*1/2相位延迟)。

%J_HW1=[exp(i*pi) 0; 0 1];%包含了绝对相位相位

%WP =exp(i*pi*/2)*[exp(i*pi*/2) 0 ;0 exp(-i*pi*/2)] % 绝对相位+SU2的形式

% 该形式包含了四个波片的作用了，可忽略四个波片带来的相位延迟，因为是4pi,两个周期，相当于没有影响。
slm2_J{ii,jj}=...
1/2*[exp(1i*phi2(ii,jj))+1   exp(1i*phi2(ii,jj))-1;...
      exp(1i*phi2(ii,jj))-1   exp(1i*phi2(ii,jj))+1];
  
 
slm3_J{ii,jj} = [exp(1i*phi3(ii,jj)) 0; 0 1];


%%  3个slm分别对应的mm

slm1_mm{ii,jj}=U*kron((slm1_J{ii,jj}),conj(slm1_J{ii,jj}))*inv(U);
slm2_mm{ii,jj}=U*kron((slm2_J{ii,jj}),conj(slm2_J{ii,jj}))*inv(U);
slm3_mm{ii,jj}=U*kron((slm3_J{ii,jj}),conj(slm3_J{ii,jj}))*inv(U);



%% 利用3个slm构造组成相应的elliptical retarder--jones matrix，需要加上绝对相位1/2*（phi1+phi2+phi3）
dynamic_phase =1/2 * (phi1(ii,jj) + ...
                             phi2(ii,jj) + ...
                             phi3(ii,jj));%绝对相位
                         
J_S =exp(i*dynamic_phase)*1/2*[  (exp(i*phi2(ii,jj)/2)+exp(-i*phi2(ii,jj)/2))*exp(i*(phi1(ii,jj)+phi3(ii,jj))/2)           (exp(i*phi2(ii,jj)/2)-exp(-i*phi2(ii,jj)/2))*exp(i*(phi3(ii,jj)-phi1(ii,jj))/2); 
            (exp(i*phi2(ii,jj)/2)-exp(-i*phi2(ii,jj)/2))*exp(i*(phi1(ii,jj)-phi3(ii,jj))/2)          (exp(i*phi2(ii,jj)/2)+exp(-i*phi2(ii,jj)/2))*exp(-i*(phi1(ii,jj)+phi3(ii,jj))/2)]; 

slm123_dp(ii,jj)=dynamic_phase;%存储3个slm组成的椭圆延迟器绝对相位

%% 三个水平放置的slm

J_SLM1{ii,jj} = [exp(1i*phi1(ii,jj)) 0; 0 1];

J_SLM2{ii,jj} = [exp(1i*phi2(ii,jj)) 0; 0 1];

J_SLM3{ii,jj} = [exp(1i*(phi3(ii,jj))) 0; 0 1];


%% 半波片
 HWP1= i* [cos(2*(pi/16)) sin(2*(pi/16));
          sin(2*(pi/16)) -cos(2*(pi/16))];
      
 HWP2= i* [cos(2*(-pi/16)) sin(2*(-pi/16));
          sin(2*(-pi/16)) -cos(2*(-pi/16))];
      
 HWP3= i* [cos(2*(pi/16)) sin(2*(pi/16));
          sin(2*(pi/16)) -cos(2*(pi/16))];
      
 HWP4= i* [cos(2*(-pi/16)) sin(2*(-pi/16));
          sin(2*(-pi/16)) -cos(2*(-pi/16))];
 
%% 取反

 HWP1_s= i* [cos(2*(-pi/16)) sin(2*(-pi/16));
          sin(2*(-pi/16)) -cos(2*(-pi/16))];
      
 HWP2_s= i* [cos(2*(pi/16)) sin(2*(pi/16));
          sin(2*(pi/16)) -cos(2*(pi/16))];


%% 依次加上波片
J_S0 = J_SLM3{ii,jj}* J_SLM2{ii,jj}*J_SLM1{ii,jj}; 
J_S1 = J_SLM3{ii,jj}* J_SLM2{ii,jj}*HWP1*J_SLM1{ii,jj};
J_S2= J_SLM3{ii,jj}* J_SLM2{ii,jj}*HWP2*HWP1*J_SLM1{ii,jj};
J_S3= J_SLM3{ii,jj}* HWP4*J_SLM2{ii,jj}*HWP2*HWP1*J_SLM1{ii,jj};
% J_S4= J_SLM3{ii,jj}* HWP2*HWP1*J_SLM2{ii,jj}* HWP2*HWP1*J_SLM1{ii,jj};
J_S4= J_SLM3{ii,jj}* HWP3*HWP4*J_SLM2{ii,jj}*HWP2*HWP1*J_SLM1{ii,jj};


%%模拟16种不同半波片摆放情况
%1  1-2-2-1
J_S4_1= J_SLM3{ii,jj}* HWP1*HWP2*J_SLM2{ii,jj}* HWP2*HWP1*J_SLM1{ii,jj};
J_S4_1_M{ii,jj}=U*kron((J_S4_1),conj(J_S4_1))*inv(U);
%2  1-2-2s-1
J_S4_2= J_SLM3{ii,jj}* HWP1*HWP2*J_SLM2{ii,jj}* HWP2_s*HWP1*J_SLM1{ii,jj};
J_S4_2_M{ii,jj}=U*kron((J_S4_2),conj(J_S4_2))*inv(U);
%3  1-2s-2-1
J_S4_3= J_SLM3{ii,jj}* HWP1*HWP2_s*J_SLM2{ii,jj}* HWP2*HWP1*J_SLM1{ii,jj};
J_S4_3_M{ii,jj}=U*kron((J_S4_3),conj(J_S4_3))*inv(U);
%4  1s-2-2-1
J_S4_4= J_SLM3{ii,jj}* HWP1_s*HWP2*J_SLM2{ii,jj}* HWP2*HWP1*J_SLM1{ii,jj};
J_S4_4_M{ii,jj}=U*kron((J_S4_4),conj(J_S4_4))*inv(U);

%5  1-2s-2s-1
J_S4_5= J_SLM3{ii,jj}* HWP1*HWP2_s*J_SLM2{ii,jj}* HWP2_s*HWP1*J_SLM1{ii,jj};
J_S4_5_M{ii,jj}=U*kron((J_S4_5),conj(J_S4_5))*inv(U);
%6  1s-2s-2-1
J_S4_6= J_SLM3{ii,jj}* HWP1_s*HWP2_s*J_SLM2{ii,jj}* HWP2*HWP1*J_SLM1{ii,jj};
J_S4_6_M{ii,jj}=U*kron((J_S4_6),conj(J_S4_6))*inv(U);
%7  1s-2-2s-1
J_S4_7= J_SLM3{ii,jj}* HWP1_s*HWP2*J_SLM2{ii,jj}* HWP2_s*HWP1*J_SLM1{ii,jj};
J_S4_7_M{ii,jj}=U*kron((J_S4_7),conj(J_S4_7))*inv(U);
%8  1s-2s-2s-1
J_S4_8= J_SLM3{ii,jj}* HWP1_s*HWP2_s*J_SLM2{ii,jj}* HWP2_s*HWP1*J_SLM1{ii,jj};
J_S4_8_M{ii,jj}=U*kron((J_S4_8),conj(J_S4_8))*inv(U);
%9  1-2-2-1s
J_S4_9= J_SLM3{ii,jj}* HWP1*HWP2*J_SLM2{ii,jj}* HWP2*HWP1_s*J_SLM1{ii,jj};
J_S4_9_M{ii,jj}=U*kron((J_S4_9),conj(J_S4_9))*inv(U);
%10  1-2-2s-1s
J_S4_10= J_SLM3{ii,jj}* HWP1*HWP2*J_SLM2{ii,jj}* HWP2_s*HWP1_s*J_SLM1{ii,jj};
J_S4_10_M{ii,jj}=U*kron((J_S4_10),conj(J_S4_10))*inv(U);
%11  1-2s-2-1s
J_S4_11= J_SLM3{ii,jj}* HWP1*HWP2_s*J_SLM2{ii,jj}* HWP2*HWP1_s*J_SLM1{ii,jj};
J_S4_11_M{ii,jj}=U*kron((J_S4_11),conj(J_S4_11))*inv(U);
%12  1s-2-2-1s
J_S4_12= J_SLM3{ii,jj}* HWP1_s*HWP2*J_SLM2{ii,jj}* HWP2*HWP1_s*J_SLM1{ii,jj};
J_S4_12_M{ii,jj}=U*kron((J_S4_12),conj(J_S4_12))*inv(U);
%13  1-2s-2s-1s
J_S4_13= J_SLM3{ii,jj}* HWP1*HWP2_s*J_SLM2{ii,jj}* HWP2_s*HWP1_s*J_SLM1{ii,jj};
J_S4_13_M{ii,jj}=U*kron((J_S4_13),conj(J_S4_13))*inv(U);
%14  1s-2-2s-1s
J_S4_14= J_SLM3{ii,jj}* HWP1_s*HWP2*J_SLM2{ii,jj}* HWP2_s*HWP1_s*J_SLM1{ii,jj};
J_S4_14_M{ii,jj}=U*kron((J_S4_14),conj(J_S4_14))*inv(U);
%15  1s-2s-2-1s
J_S4_15= J_SLM3{ii,jj}* HWP1_s*HWP2_s*J_SLM2{ii,jj}* HWP2*HWP1_s*J_SLM1{ii,jj};
J_S4_15_M{ii,jj}=U*kron((J_S4_15),conj(J_S4_15))*inv(U);
%16  1s-2s-2s-1s
J_S4_16= J_SLM3{ii,jj}* HWP1_s*HWP2_s*J_SLM2{ii,jj}* HWP2_s*HWP1_s*J_SLM1{ii,jj};
J_S4_16_M{ii,jj}=U*kron((J_S4_16),conj(J_S4_16))*inv(U);

slm123_J_sim{ii,jj}=J_S;
slm123_J_theory{ii,jj}=J_E;

slm123_J_sim{ii,jj}=U*kron((J_S),conj(J_S))*inv(U);

slm123_mm_theory{ii,jj} = U*kron(J_E,conj(J_E))*inv(U);


%% 3个slm构造总的elliptical retarder的mm


SLM123_H=J_SLM3{ii,jj}*J_SLM2{ii,jj}*J_SLM1{ii,jj};%3个水平放置的SLM的琼斯矩阵

SLM123_MM{ii,jj}=U*kron((SLM123_H),conj(SLM123_H))*inv(U);%3个水平放置的SLM的穆勒矩阵

slm123_mm_sim{ii,jj} = U*kron((J_S),conj(J_S))*inv(U);  %3个SLM模拟arbitrary retarder的穆勒矩阵    




slm123_J_sim_HWP0{ii,jj}=U*kron((J_S0),conj(J_S0))*inv(U);
slm123_J_sim_HWP1{ii,jj}=U*kron((J_S1),conj(J_S1))*inv(U);
slm123_J_sim_HWP12{ii,jj}=U*kron((J_S2),conj(J_S2))*inv(U);
slm123_J_sim_HWP123{ii,jj}=U*kron((J_S3),conj(J_S3))*inv(U);
slm123_J_sim_HWP1234{ii,jj}= U*kron((J_S4),conj(J_S4))*inv(U);



S_output{ii,jj} = slm123_mm_sim{ii,jj}*S_input;

S_input1{ii,jj}= S_input;
                
        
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



figure;
% h1=subplot(4,3,1);
% p1 = get(h1, 'pos');
% p1(3) =0.1;p1(4)=0.15;
% set(h1,'pos',p1);
%% 
% scale2=0.015;
% gap2= 0.04;
% fill2=1;
% plot_ellipisoid(Skymion,scale2,gap2,fill2);
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Skymion-'+ string(Name));
% axis equal;

% h3=subplot(4,3,2);
% p3 = get(h3, 'pos');
% p3(3) =0.1;p3(4)=0.15;
% set(h3, 'pos', p3);
% imagesc(delta);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('delta')
% axis equal;
% xlim([0 size(delta,1)]);
% ylim([0 size(delta,1)]); 
% 
% 
% h2=subplot(4,3,3);
% p2 = get(h2, 'pos');
% p2(3) =0.1;p2(4)=0.15;
% set(h2,'pos',p2);
% imagesc(theta);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('theta')
% axis equal;
% xlim([0 size(theta,1)]);
% ylim([0 size(theta,1)]);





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

% h4=subplot(4,3,4);
% p4= get(h4, 'pos');
% p4(3) =0.1;p4(4)=0.15;
% set(h4, 'pos', p4);hold on;
% axis equal;
% xlim([0 Nseg]);
% ylim([0 Nseg]);
% 
% for ii=1:Nseg
%     for jj=1:Nseg
%         
% %        if  R_range(ii,jj) <= (sizes+1)/2 
%          s1=sx(ii,jj);s2=sy(ii,jj);s3=sz(ii,jj);
% 
% 
% %         if s3<0
% %             
% %             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(-s3))]);
% %         else
% %             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(-s3).^3)]);
% %         end
% %         
%         
%         if s3<0
%             
%             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(s3).^3)]);
%         else
%             color=hsl2rgb([ztheta1(ii,jj) 1 (0.5+0.5*(s3))]);
%         end
%         
%          plot(jj,ii,'.','Color',color,'MarkerSize',10);axis ij
% 
% %        end
%     end
% end
% 
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');colorbar;colormap('HSV');
% set(gcf,'InvertHardCopy','off');title('Skyrmion-orientation')


% figure,imagesc(sy)
% for ii=2:(length(sx)-1)
%     for jj=2:(length(sx)-1)
%         
%         ev=[sx(ii,jj),sy(ii,jj),sz(ii,jj)];
%         
%         px=([sx(ii+1,jj),sy(ii+1,jj),sz(ii+1,jj)]-[sx(ii-1,jj),sy(ii-1,jj),sz(ii-1,jj)])/2;
%         py=([sx(ii,jj+1),sy(ii,jj+1),sz(ii,jj+1)]-[sx(ii,jj-1),sy(ii,jj-1),sz(ii,jj-1)])/2;
%         
% %         
% %         px=([sx(ii,jj),sy(ii,jj),sz(ii,jj)]-[sx(ii-1,jj),sy(ii-1,jj),sz(ii-1,jj)]);
% %         py=([sx(ii,jj),sy(ii,jj),sz(ii,jj)]-[sx(ii,jj-1),sy(ii,jj-1),sz(ii,jj-1)]);
%         
%         evxy=cross(px,py);
%         Ns(ii,jj)=dot(ev,evxy);
%         
%     end
% end
% 
% h5=subplot(4,3,5);
% p5= get(h5, 'pos');
% p5(3) =0.1;p5(4)=0.15;
% set(h5, 'pos', p5);hold on;
% imagesc(Ns);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');axis ij
% axis equal;
% xlim([0 size(Ns,1)]);
% ylim([0 size(Ns,1)]);
% 
% set(gcf,'InvertHardCopy','off');title('Skyrmion-density')
% 
% Skyrmion_Number=sum(sum(Ns))/4/pi

% h6=subplot(4,3,6);
% p6 = get(h6, 'pos');
% p6(3) =0.1;p6(4)=0.15;
% set(h6,'pos',p6);
% scale3=0.015;
% gap3=0.04;
% fill3=0;
% plot_ellipisoid(Final_matrix1,scale3,gap3,fill3);
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Elliptical-retarder-axis');
% axis equal;

% figure;
% imagesc(ztheta1);colorbar;colormap('HSV');

% h7=subplot(4,3,7);
% p7 = get(h7, 'pos');
% p7(3) =0.1;p7(4)=0.15;
% set(h7,'pos',p7);
% imagesc(phi1,[0 2*pi]);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Phi1');
% axis equal;
% xlim([0 size(phi1,1)]);
% ylim([0 size(phi1,1)]);


% h8=subplot(4,3,8);
% p8 = get(h8, 'pos');
% p8(3) =0.1;p8(4)=0.15;
% set(h8,'pos',p8);
% imagesc(phi2,[0 2*pi]);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Phi2');
% axis equal;
% xlim([0 size(phi2,1)]);
% ylim([0 size(phi2,1)]);
% 
% 
% h9=subplot(4,3,9);
% p9 = get(h9, 'pos');
% p9(3) =0.1;p9(4)=0.15;
% set(h9,'pos',p9);
% imagesc(phi3,[0 2*pi]);colorbar;set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Phi3');
% axis equal;
% xlim([0 size(phi3,1)]);
% ylim([0 size(phi3,1)]);


%  将光场保存到当前路径当中
% save('Light_skyrmion.mat','Final_matrix');
%% 画mueller矩阵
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

%% 16个模拟的矩阵

%1  1-2-2-1
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_1_M{n,m}(1,1);  m12(n,m) = J_S4_1_M{n,m}(1,2);  m13(n,m) = J_S4_1_M{n,m}(1,3);  m14(n,m) = J_S4_1_M{n,m}(1,4);
%         m21(n,m) = J_S4_1_M{n,m}(2,1);  m22(n,m) = J_S4_1_M{n,m}(2,2);  m23(n,m) = J_S4_1_M{n,m}(2,3);  m24(n,m) = J_S4_1_M{n,m}(2,4);
%         m31(n,m) = J_S4_1_M{n,m}(3,1);  m32(n,m) = J_S4_1_M{n,m}(3,2);  m33(n,m) = J_S4_1_M{n,m}(3,3);  m34(n,m) = J_S4_1_M{n,m}(3,4);
%         m41(n,m) = J_S4_1_M{n,m}(4,1);  m42(n,m) = J_S4_1_M{n,m}(4,2);  m43(n,m) = J_S4_1_M{n,m}(4,3);  m44(n,m) = J_S4_1_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_1_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% 
% %2  1-2-2s-1
% for n = 1:Size
%     for m = 1:Size      
%         m11(n,m) = J_S4_2_M{n,m}(1,1);  m12(n,m) = J_S4_2_M{n,m}(1,2);  m13(n,m) = J_S4_2_M{n,m}(1,3);  m14(n,m) = J_S4_2_M{n,m}(1,4);
%         m21(n,m) = J_S4_2_M{n,m}(2,1);  m22(n,m) = J_S4_2_M{n,m}(2,2);  m23(n,m) = J_S4_2_M{n,m}(2,3);  m24(n,m) = J_S4_2_M{n,m}(2,4);
%         m31(n,m) = J_S4_2_M{n,m}(3,1);  m32(n,m) = J_S4_2_M{n,m}(3,2);  m33(n,m) = J_S4_2_M{n,m}(3,3);  m34(n,m) = J_S4_2_M{n,m}(3,4);
%         m41(n,m) = J_S4_2_M{n,m}(4,1);  m42(n,m) = J_S4_2_M{n,m}(4,2);  m43(n,m) = J_S4_2_M{n,m}(4,3);  m44(n,m) = J_S4_2_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_2_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% 
% %3  1-2s-2-1
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_3_M{n,m}(1,1);  m12(n,m) = J_S4_3_M{n,m}(1,2);  m13(n,m) = J_S4_3_M{n,m}(1,3);  m14(n,m) = J_S4_3_M{n,m}(1,4);
%         m21(n,m) = J_S4_3_M{n,m}(2,1);  m22(n,m) = J_S4_3_M{n,m}(2,2);  m23(n,m) = J_S4_3_M{n,m}(2,3);  m24(n,m) = J_S4_3_M{n,m}(2,4);
%         m31(n,m) = J_S4_3_M{n,m}(3,1);  m32(n,m) = J_S4_3_M{n,m}(3,2);  m33(n,m) = J_S4_3_M{n,m}(3,3);  m34(n,m) = J_S4_3_M{n,m}(3,4);
%         m41(n,m) = J_S4_3_M{n,m}(4,1);  m42(n,m) = J_S4_3_M{n,m}(4,2);  m43(n,m) = J_S4_3_M{n,m}(4,3);  m44(n,m) = J_S4_3_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_3_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %4  1s-2-2-1
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_4_M{n,m}(1,1);  m12(n,m) = J_S4_4_M{n,m}(1,2);  m13(n,m) = J_S4_4_M{n,m}(1,3);  m14(n,m) = J_S4_4_M{n,m}(1,4);
%         m21(n,m) = J_S4_4_M{n,m}(2,1);  m22(n,m) = J_S4_4_M{n,m}(2,2);  m23(n,m) = J_S4_4_M{n,m}(2,3);  m24(n,m) = J_S4_4_M{n,m}(2,4);
%         m31(n,m) = J_S4_4_M{n,m}(3,1);  m32(n,m) = J_S4_4_M{n,m}(3,2);  m33(n,m) = J_S4_4_M{n,m}(3,3);  m34(n,m) = J_S4_4_M{n,m}(3,4);
%         m41(n,m) = J_S4_4_M{n,m}(4,1);  m42(n,m) = J_S4_4_M{n,m}(4,2);  m43(n,m) = J_S4_4_M{n,m}(4,3);  m44(n,m) = J_S4_4_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_4_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %5  1-2s-2s-1
% 
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_5_M{n,m}(1,1);  m12(n,m) = J_S4_5_M{n,m}(1,2);  m13(n,m) = J_S4_5_M{n,m}(1,3);  m14(n,m) = J_S4_5_M{n,m}(1,4);
%         m21(n,m) = J_S4_5_M{n,m}(2,1);  m22(n,m) = J_S4_5_M{n,m}(2,2);  m23(n,m) = J_S4_5_M{n,m}(2,3);  m24(n,m) = J_S4_5_M{n,m}(2,4);
%         m31(n,m) = J_S4_5_M{n,m}(3,1);  m32(n,m) = J_S4_5_M{n,m}(3,2);  m33(n,m) = J_S4_5_M{n,m}(3,3);  m34(n,m) = J_S4_5_M{n,m}(3,4);
%         m41(n,m) = J_S4_5_M{n,m}(4,1);  m42(n,m) = J_S4_5_M{n,m}(4,2);  m43(n,m) = J_S4_5_M{n,m}(4,3);  m44(n,m) = J_S4_5_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_5_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %6  1s-2s-2-1
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_6_M{n,m}(1,1);  m12(n,m) = J_S4_6_M{n,m}(1,2);  m13(n,m) = J_S4_6_M{n,m}(1,3);  m14(n,m) = J_S4_6_M{n,m}(1,4);
%         m21(n,m) = J_S4_6_M{n,m}(2,1);  m22(n,m) = J_S4_6_M{n,m}(2,2);  m23(n,m) = J_S4_6_M{n,m}(2,3);  m24(n,m) = J_S4_6_M{n,m}(2,4);
%         m31(n,m) = J_S4_6_M{n,m}(3,1);  m32(n,m) = J_S4_6_M{n,m}(3,2);  m33(n,m) = J_S4_6_M{n,m}(3,3);  m34(n,m) = J_S4_6_M{n,m}(3,4);
%         m41(n,m) = J_S4_6_M{n,m}(4,1);  m42(n,m) = J_S4_6_M{n,m}(4,2);  m43(n,m) = J_S4_6_M{n,m}(4,3);  m44(n,m) = J_S4_6_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_6_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %7  1s-2-2s-1
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_7_M{n,m}(1,1);  m12(n,m) = J_S4_7_M{n,m}(1,2);  m13(n,m) = J_S4_7_M{n,m}(1,3);  m14(n,m) = J_S4_7_M{n,m}(1,4);
%         m21(n,m) = J_S4_7_M{n,m}(2,1);  m22(n,m) = J_S4_7_M{n,m}(2,2);  m23(n,m) = J_S4_7_M{n,m}(2,3);  m24(n,m) = J_S4_7_M{n,m}(2,4);
%         m31(n,m) = J_S4_7_M{n,m}(3,1);  m32(n,m) = J_S4_7_M{n,m}(3,2);  m33(n,m) = J_S4_7_M{n,m}(3,3);  m34(n,m) = J_S4_7_M{n,m}(3,4);
%         m41(n,m) = J_S4_7_M{n,m}(4,1);  m42(n,m) = J_S4_7_M{n,m}(4,2);  m43(n,m) = J_S4_7_M{n,m}(4,3);  m44(n,m) = J_S4_7_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_7_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %8  1s-2s-2s-1
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_8_M{n,m}(1,1);  m12(n,m) = J_S4_8_M{n,m}(1,2);  m13(n,m) = J_S4_8_M{n,m}(1,3);  m14(n,m) = J_S4_8_M{n,m}(1,4);
%         m21(n,m) = J_S4_8_M{n,m}(2,1);  m22(n,m) = J_S4_8_M{n,m}(2,2);  m23(n,m) = J_S4_8_M{n,m}(2,3);  m24(n,m) = J_S4_8_M{n,m}(2,4);
%         m31(n,m) = J_S4_8_M{n,m}(3,1);  m32(n,m) = J_S4_8_M{n,m}(3,2);  m33(n,m) = J_S4_8_M{n,m}(3,3);  m34(n,m) = J_S4_8_M{n,m}(3,4);
%         m41(n,m) = J_S4_8_M{n,m}(4,1);  m42(n,m) = J_S4_8_M{n,m}(4,2);  m43(n,m) = J_S4_8_M{n,m}(4,3);  m44(n,m) = J_S4_8_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_8_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %9  1-2-2-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_9_M{n,m}(1,1);  m12(n,m) = J_S4_9_M{n,m}(1,2);  m13(n,m) = J_S4_9_M{n,m}(1,3);  m14(n,m) = J_S4_9_M{n,m}(1,4);
%         m21(n,m) = J_S4_9_M{n,m}(2,1);  m22(n,m) = J_S4_9_M{n,m}(2,2);  m23(n,m) = J_S4_9_M{n,m}(2,3);  m24(n,m) = J_S4_9_M{n,m}(2,4);
%         m31(n,m) = J_S4_9_M{n,m}(3,1);  m32(n,m) = J_S4_9_M{n,m}(3,2);  m33(n,m) = J_S4_9_M{n,m}(3,3);  m34(n,m) = J_S4_9_M{n,m}(3,4);
%         m41(n,m) = J_S4_9_M{n,m}(4,1);  m42(n,m) = J_S4_9_M{n,m}(4,2);  m43(n,m) = J_S4_9_M{n,m}(4,3);  m44(n,m) = J_S4_9_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_9_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
%                
% %10  1-2-2s-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_10_M{n,m}(1,1);  m12(n,m) = J_S4_10_M{n,m}(1,2);  m13(n,m) = J_S4_10_M{n,m}(1,3);  m14(n,m) = J_S4_10_M{n,m}(1,4);
%         m21(n,m) = J_S4_10_M{n,m}(2,1);  m22(n,m) = J_S4_10_M{n,m}(2,2);  m23(n,m) = J_S4_10_M{n,m}(2,3);  m24(n,m) = J_S4_10_M{n,m}(2,4);
%         m31(n,m) = J_S4_10_M{n,m}(3,1);  m32(n,m) = J_S4_10_M{n,m}(3,2);  m33(n,m) = J_S4_10_M{n,m}(3,3);  m34(n,m) = J_S4_10_M{n,m}(3,4);
%         m41(n,m) = J_S4_10_M{n,m}(4,1);  m42(n,m) = J_S4_10_M{n,m}(4,2);  m43(n,m) = J_S4_10_M{n,m}(4,3);  m44(n,m) = J_S4_10_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_10_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %11  1-2s-2-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_11_M{n,m}(1,1);  m12(n,m) = J_S4_11_M{n,m}(1,2);  m13(n,m) = J_S4_11_M{n,m}(1,3);  m14(n,m) = J_S4_11_M{n,m}(1,4);
%         m21(n,m) = J_S4_11_M{n,m}(2,1);  m22(n,m) = J_S4_11_M{n,m}(2,2);  m23(n,m) = J_S4_11_M{n,m}(2,3);  m24(n,m) = J_S4_11_M{n,m}(2,4);
%         m31(n,m) = J_S4_11_M{n,m}(3,1);  m32(n,m) = J_S4_11_M{n,m}(3,2);  m33(n,m) = J_S4_11_M{n,m}(3,3);  m34(n,m) = J_S4_11_M{n,m}(3,4);
%         m41(n,m) = J_S4_11_M{n,m}(4,1);  m42(n,m) = J_S4_11_M{n,m}(4,2);  m43(n,m) = J_S4_11_M{n,m}(4,3);  m44(n,m) = J_S4_11_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_11_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %12  1s-2-2-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_12_M{n,m}(1,1);  m12(n,m) = J_S4_12_M{n,m}(1,2);  m13(n,m) = J_S4_12_M{n,m}(1,3);  m14(n,m) = J_S4_12_M{n,m}(1,4);
%         m21(n,m) = J_S4_12_M{n,m}(2,1);  m22(n,m) = J_S4_12_M{n,m}(2,2);  m23(n,m) = J_S4_12_M{n,m}(2,3);  m24(n,m) = J_S4_12_M{n,m}(2,4);
%         m31(n,m) = J_S4_12_M{n,m}(3,1);  m32(n,m) = J_S4_12_M{n,m}(3,2);  m33(n,m) = J_S4_12_M{n,m}(3,3);  m34(n,m) = J_S4_12_M{n,m}(3,4);
%         m41(n,m) = J_S4_12_M{n,m}(4,1);  m42(n,m) = J_S4_12_M{n,m}(4,2);  m43(n,m) = J_S4_12_M{n,m}(4,3);  m44(n,m) = J_S4_12_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_12_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %13  1-2s-2s-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_13_M{n,m}(1,1);  m12(n,m) = J_S4_13_M{n,m}(1,2);  m13(n,m) = J_S4_13_M{n,m}(1,3);  m14(n,m) = J_S4_13_M{n,m}(1,4);
%         m21(n,m) = J_S4_13_M{n,m}(2,1);  m22(n,m) = J_S4_13_M{n,m}(2,2);  m23(n,m) = J_S4_13_M{n,m}(2,3);  m24(n,m) = J_S4_13_M{n,m}(2,4);
%         m31(n,m) = J_S4_13_M{n,m}(3,1);  m32(n,m) = J_S4_13_M{n,m}(3,2);  m33(n,m) = J_S4_13_M{n,m}(3,3);  m34(n,m) = J_S4_13_M{n,m}(3,4);
%         m41(n,m) = J_S4_13_M{n,m}(4,1);  m42(n,m) = J_S4_13_M{n,m}(4,2);  m43(n,m) = J_S4_13_M{n,m}(4,3);  m44(n,m) = J_S4_13_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_13_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %14  1s-2-2s-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_14_M{n,m}(1,1);  m12(n,m) = J_S4_14_M{n,m}(1,2);  m13(n,m) = J_S4_14_M{n,m}(1,3);  m14(n,m) = J_S4_14_M{n,m}(1,4);
%         m21(n,m) = J_S4_14_M{n,m}(2,1);  m22(n,m) = J_S4_14_M{n,m}(2,2);  m23(n,m) = J_S4_14_M{n,m}(2,3);  m24(n,m) = J_S4_14_M{n,m}(2,4);
%         m31(n,m) = J_S4_14_M{n,m}(3,1);  m32(n,m) = J_S4_14_M{n,m}(3,2);  m33(n,m) = J_S4_14_M{n,m}(3,3);  m34(n,m) = J_S4_14_M{n,m}(3,4);
%         m41(n,m) = J_S4_14_M{n,m}(4,1);  m42(n,m) = J_S4_14_M{n,m}(4,2);  m43(n,m) = J_S4_14_M{n,m}(4,3);  m44(n,m) = J_S4_14_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_14_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %15  1s-2s-2-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_15_M{n,m}(1,1);  m12(n,m) = J_S4_15_M{n,m}(1,2);  m13(n,m) = J_S4_15_M{n,m}(1,3);  m14(n,m) = J_S4_15_M{n,m}(1,4);
%         m21(n,m) = J_S4_15_M{n,m}(2,1);  m22(n,m) = J_S4_15_M{n,m}(2,2);  m23(n,m) = J_S4_15_M{n,m}(2,3);  m24(n,m) = J_S4_15_M{n,m}(2,4);
%         m31(n,m) = J_S4_15_M{n,m}(3,1);  m32(n,m) = J_S4_15_M{n,m}(3,2);  m33(n,m) = J_S4_15_M{n,m}(3,3);  m34(n,m) = J_S4_15_M{n,m}(3,4);
%         m41(n,m) = J_S4_15_M{n,m}(4,1);  m42(n,m) = J_S4_15_M{n,m}(4,2);  m43(n,m) = J_S4_15_M{n,m}(4,3);  m44(n,m) = J_S4_15_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_15_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% %16  1s-2s-2s-1s
% 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = J_S4_16_M{n,m}(1,1);  m12(n,m) = J_S4_16_M{n,m}(1,2);  m13(n,m) = J_S4_16_M{n,m}(1,3);  m14(n,m) = J_S4_16_M{n,m}(1,4);
%         m21(n,m) = J_S4_16_M{n,m}(2,1);  m22(n,m) = J_S4_16_M{n,m}(2,2);  m23(n,m) = J_S4_16_M{n,m}(2,3);  m24(n,m) = J_S4_16_M{n,m}(2,4);
%         m31(n,m) = J_S4_16_M{n,m}(3,1);  m32(n,m) = J_S4_16_M{n,m}(3,2);  m33(n,m) = J_S4_16_M{n,m}(3,3);  m34(n,m) = J_S4_16_M{n,m}(3,4);
%         m41(n,m) = J_S4_16_M{n,m}(4,1);  m42(n,m) = J_S4_16_M{n,m}(4,2);  m43(n,m) = J_S4_16_M{n,m}(4,3);  m44(n,m) = J_S4_16_M{n,m}(4,4);
%     end
% end
% 
% 
% J_S4_16_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
               
               
%%  3个slm对应的mm
for n = 1:Size
    for m = 1:Size        
   
        m11(n,m) = slm123_mm_sim{n,m}(1,1);  m12(n,m) = slm123_mm_sim{n,m}(1,2);  m13(n,m) = slm123_mm_sim{n,m}(1,3);  m14(n,m) = slm123_mm_sim{n,m}(1,4);
        m21(n,m) = slm123_mm_sim{n,m}(2,1);  m22(n,m) = slm123_mm_sim{n,m}(2,2);  m23(n,m) = slm123_mm_sim{n,m}(2,3);  m24(n,m) = slm123_mm_sim{n,m}(2,4);
        m31(n,m) = slm123_mm_sim{n,m}(3,1);  m32(n,m) = slm123_mm_sim{n,m}(3,2);  m33(n,m) = slm123_mm_sim{n,m}(3,3);  m34(n,m) = slm123_mm_sim{n,m}(3,4);
        m41(n,m) = slm123_mm_sim{n,m}(4,1);  m42(n,m) = slm123_mm_sim{n,m}(4,2);  m43(n,m) = slm123_mm_sim{n,m}(4,3);  m44(n,m) = slm123_mm_sim{n,m}(4,4);
       
    end
end


slm123_sim_MM = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)];
               
 save('slm123_sim_MM_'+ string(Name)+'.mat',...
       'm11','m12','m13','m14',...
       'm21','m22','m23','m24',...
       'm31','m32','m33','m34',...
       'm41','m42','m43','m44');

   
% %%%%% Save .mat
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m11.mat', 'm11');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m12.mat', 'm12');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m13.mat', 'm13');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m14.mat', 'm14');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m21.mat', 'm21');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m22.mat', 'm22');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m23.mat', 'm23');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m24.mat', 'm24');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m31.mat', 'm31');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m32.mat', 'm32');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m33.mat', 'm33');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m34.mat', 'm34');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m41.mat', 'm41');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m42.mat', 'm42');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m43.mat', 'm43');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m44.mat', 'm44');

%% 3个slm理论对应的elliptical retarder mueller matrix
for n = 1:Size
    for m = 1:Size        

        m11(n,m) = slm123_mm_theory{n,m}(1,1);  m12(n,m) = slm123_mm_theory{n,m}(1,2);  m13(n,m) = slm123_mm_theory{n,m}(1,3);  m14(n,m) = slm123_mm_theory{n,m}(1,4);
        m21(n,m) = slm123_mm_theory{n,m}(2,1);  m22(n,m) = slm123_mm_theory{n,m}(2,2);  m23(n,m) = slm123_mm_theory{n,m}(2,3);  m24(n,m) = slm123_mm_theory{n,m}(2,4);
        m31(n,m) = slm123_mm_theory{n,m}(3,1);  m32(n,m) = slm123_mm_theory{n,m}(3,2);  m33(n,m) = slm123_mm_theory{n,m}(3,3);  m34(n,m) = slm123_mm_theory{n,m}(3,4);
        m41(n,m) = slm123_mm_theory{n,m}(4,1);  m42(n,m) = slm123_mm_theory{n,m}(4,2);  m43(n,m) = slm123_mm_theory{n,m}(4,3);  m44(n,m) = slm123_mm_theory{n,m}(4,4);
    
    end
end


slm123_theory_MM = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)]; 
%%  slm1的muller矩阵
for n = 1:Size
    for m = 1:Size        
      
        m11(n,m) = slm1_mm{n,m}(1,1);  m12(n,m) = slm1_mm{n,m}(1,2);  m13(n,m) = slm1_mm{n,m}(1,3);  m14(n,m) = slm1_mm{n,m}(1,4);
        m21(n,m) = slm1_mm{n,m}(2,1);  m22(n,m) = slm1_mm{n,m}(2,2);  m23(n,m) = slm1_mm{n,m}(2,3);  m24(n,m) = slm1_mm{n,m}(2,4);
        m31(n,m) = slm1_mm{n,m}(3,1);  m32(n,m) = slm1_mm{n,m}(3,2);  m33(n,m) = slm1_mm{n,m}(3,3);  m34(n,m) = slm1_mm{n,m}(3,4);
        m41(n,m) = slm1_mm{n,m}(4,1);  m42(n,m) = slm1_mm{n,m}(4,2);  m43(n,m) = slm1_mm{n,m}(4,3);  m44(n,m) = slm1_mm{n,m}(4,4);
      
    end
end


slm1_MM = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)]; 
%%  slm2的muller矩阵
for n = 1:Size
    for m = 1:Size        
       
        m11(n,m) = slm2_mm{n,m}(1,1);  m12(n,m) = slm2_mm{n,m}(1,2);  m13(n,m) = slm2_mm{n,m}(1,3);  m14(n,m) = slm2_mm{n,m}(1,4);
        m21(n,m) = slm2_mm{n,m}(2,1);  m22(n,m) = slm2_mm{n,m}(2,2);  m23(n,m) = slm2_mm{n,m}(2,3);  m24(n,m) = slm2_mm{n,m}(2,4);
        m31(n,m) = slm2_mm{n,m}(3,1);  m32(n,m) = slm2_mm{n,m}(3,2);  m33(n,m) = slm2_mm{n,m}(3,3);  m34(n,m) = slm2_mm{n,m}(3,4);
        m41(n,m) = slm2_mm{n,m}(4,1);  m42(n,m) = slm2_mm{n,m}(4,2);  m43(n,m) = slm2_mm{n,m}(4,3);  m44(n,m) = slm2_mm{n,m}(4,4);
     
    end
end


slm2_MM = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)];   
%%  slm3的muller矩阵
for n = 1:Size
    for m = 1:Size        
      
        m11(n,m) = slm3_mm{n,m}(1,1);  m12(n,m) = slm3_mm{n,m}(1,2);  m13(n,m) = slm3_mm{n,m}(1,3);  m14(n,m) = slm3_mm{n,m}(1,4);
        m21(n,m) = slm3_mm{n,m}(2,1);  m22(n,m) = slm3_mm{n,m}(2,2);  m23(n,m) = slm3_mm{n,m}(2,3);  m24(n,m) = slm3_mm{n,m}(2,4);
        m31(n,m) = slm3_mm{n,m}(3,1);  m32(n,m) = slm3_mm{n,m}(3,2);  m33(n,m) = slm3_mm{n,m}(3,3);  m34(n,m) = slm3_mm{n,m}(3,4);
        m41(n,m) = slm3_mm{n,m}(4,1);  m42(n,m) = slm3_mm{n,m}(4,2);  m43(n,m) = slm3_mm{n,m}(4,3);  m44(n,m) = slm3_mm{n,m}(4,4);
        
    end
end


slm3_MM = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)]; 
%% 4个波片依次叠加后的mueller matrix
 
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = slm123_J_sim_HWP0{n,m}(1,1);  m12(n,m) = slm123_J_sim_HWP0{n,m}(1,2);  m13(n,m) = slm123_J_sim_HWP0{n,m}(1,3);  m14(n,m) = slm123_J_sim_HWP0{n,m}(1,4);
%         m21(n,m) = slm123_J_sim_HWP0{n,m}(2,1);  m22(n,m) = slm123_J_sim_HWP0{n,m}(2,2);  m23(n,m) = slm123_J_sim_HWP0{n,m}(2,3);  m24(n,m) = slm123_J_sim_HWP0{n,m}(2,4);
%         m31(n,m) = slm123_J_sim_HWP0{n,m}(3,1);  m32(n,m) = slm123_J_sim_HWP0{n,m}(3,2);  m33(n,m) = slm123_J_sim_HWP0{n,m}(3,3);  m34(n,m) = slm123_J_sim_HWP0{n,m}(3,4);
%         m41(n,m) = slm123_J_sim_HWP0{n,m}(4,1);  m42(n,m) = slm123_J_sim_HWP0{n,m}(4,2);  m43(n,m) = slm123_J_sim_HWP0{n,m}(4,3);  m44(n,m) = slm123_J_sim_HWP0{n,m}(4,4);
%     end
% end
% 
% 
% slm123_J_sim_HWP0_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% 
%  
%  for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = slm123_J_sim_HWP1{n,m}(1,1);  m12(n,m) = slm123_J_sim_HWP1{n,m}(1,2);  m13(n,m) = slm123_J_sim_HWP1{n,m}(1,3);  m14(n,m) = slm123_J_sim_HWP1{n,m}(1,4);
%         m21(n,m) = slm123_J_sim_HWP1{n,m}(2,1);  m22(n,m) = slm123_J_sim_HWP1{n,m}(2,2);  m23(n,m) = slm123_J_sim_HWP1{n,m}(2,3);  m24(n,m) = slm123_J_sim_HWP1{n,m}(2,4);
%         m31(n,m) = slm123_J_sim_HWP1{n,m}(3,1);  m32(n,m) = slm123_J_sim_HWP1{n,m}(3,2);  m33(n,m) = slm123_J_sim_HWP1{n,m}(3,3);  m34(n,m) = slm123_J_sim_HWP1{n,m}(3,4);
%         m41(n,m) = slm123_J_sim_HWP1{n,m}(4,1);  m42(n,m) = slm123_J_sim_HWP1{n,m}(4,2);  m43(n,m) = slm123_J_sim_HWP1{n,m}(4,3);  m44(n,m) = slm123_J_sim_HWP1{n,m}(4,4);
%     end
% end
% 
% 
% slm123_J_sim_HWP1_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% 
%  for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = slm123_J_sim_HWP12{n,m}(1,1);  m12(n,m) = slm123_J_sim_HWP12{n,m}(1,2);  m13(n,m) = slm123_J_sim_HWP12{n,m}(1,3);  m14(n,m) = slm123_J_sim_HWP12{n,m}(1,4);
%         m21(n,m) = slm123_J_sim_HWP12{n,m}(2,1);  m22(n,m) = slm123_J_sim_HWP12{n,m}(2,2);  m23(n,m) = slm123_J_sim_HWP12{n,m}(2,3);  m24(n,m) = slm123_J_sim_HWP12{n,m}(2,4);
%         m31(n,m) = slm123_J_sim_HWP12{n,m}(3,1);  m32(n,m) = slm123_J_sim_HWP12{n,m}(3,2);  m33(n,m) = slm123_J_sim_HWP12{n,m}(3,3);  m34(n,m) = slm123_J_sim_HWP12{n,m}(3,4);
%         m41(n,m) = slm123_J_sim_HWP12{n,m}(4,1);  m42(n,m) = slm123_J_sim_HWP12{n,m}(4,2);  m43(n,m) = slm123_J_sim_HWP12{n,m}(4,3);  m44(n,m) = slm123_J_sim_HWP12{n,m}(4,4);
%     end
% end
% 
% 
% slm123_J_sim_HWP12_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
%                
%  for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = slm123_J_sim_HWP123{n,m}(1,1);  m12(n,m) = slm123_J_sim_HWP123{n,m}(1,2);  m13(n,m) = slm123_J_sim_HWP123{n,m}(1,3);  m14(n,m) = slm123_J_sim_HWP123{n,m}(1,4);
%         m21(n,m) = slm123_J_sim_HWP123{n,m}(2,1);  m22(n,m) = slm123_J_sim_HWP123{n,m}(2,2);  m23(n,m) = slm123_J_sim_HWP123{n,m}(2,3);  m24(n,m) = slm123_J_sim_HWP123{n,m}(2,4);
%         m31(n,m) = slm123_J_sim_HWP123{n,m}(3,1);  m32(n,m) = slm123_J_sim_HWP123{n,m}(3,2);  m33(n,m) = slm123_J_sim_HWP123{n,m}(3,3);  m34(n,m) = slm123_J_sim_HWP123{n,m}(3,4);
%         m41(n,m) = slm123_J_sim_HWP123{n,m}(4,1);  m42(n,m) = slm123_J_sim_HWP123{n,m}(4,2);  m43(n,m) = slm123_J_sim_HWP123{n,m}(4,3);  m44(n,m) = slm123_J_sim_HWP123{n,m}(4,4);
%     end
% end
% 
% 
% slm123_J_sim_HWP123_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];
% for n = 1:Size
%     for m = 1:Size        
%         m11(n,m) = slm123_J_sim_HWP1234{n,m}(1,1);  m12(n,m) = slm123_J_sim_HWP1234{n,m}(1,2);  m13(n,m) = slm123_J_sim_HWP1234{n,m}(1,3);  m14(n,m) = slm123_J_sim_HWP1234{n,m}(1,4);
%         m21(n,m) = slm123_J_sim_HWP1234{n,m}(2,1);  m22(n,m) = slm123_J_sim_HWP1234{n,m}(2,2);  m23(n,m) = slm123_J_sim_HWP1234{n,m}(2,3);  m24(n,m) = slm123_J_sim_HWP1234{n,m}(2,4);
%         m31(n,m) = slm123_J_sim_HWP1234{n,m}(3,1);  m32(n,m) = slm123_J_sim_HWP1234{n,m}(3,2);  m33(n,m) = slm123_J_sim_HWP1234{n,m}(3,3);  m34(n,m) = slm123_J_sim_HWP1234{n,m}(3,4);
%         m41(n,m) = slm123_J_sim_HWP1234{n,m}(4,1);  m42(n,m) = slm123_J_sim_HWP1234{n,m}(4,2);  m43(n,m) = slm123_J_sim_HWP1234{n,m}(4,3);  m44(n,m) = slm123_J_sim_HWP1234{n,m}(4,4);
%     end
% end
% 
% 
% slm123_J_sim_HWP1234_MM = [ (m11) (m12) (m13) (m14);
%                    (m21) (m22) (m23) (m24);
%                    (m31) (m32) (m33) (m34);
%                    (m41) (m42) (m43) (m44)];              
 
               
 %% 原始三个SLM的muller矩阵
 for n = 1:Size
    for m = 1:Size        
        m11(n,m) = SLM123_MM{n,m}(1,1);  m12(n,m) = SLM123_MM{n,m}(1,2);  m13(n,m) = SLM123_MM{n,m}(1,3);  m14(n,m) = SLM123_MM{n,m}(1,4);
        m21(n,m) = SLM123_MM{n,m}(2,1);  m22(n,m) = SLM123_MM{n,m}(2,2);  m23(n,m) = SLM123_MM{n,m}(2,3);  m24(n,m) = SLM123_MM{n,m}(2,4);
        m31(n,m) = SLM123_MM{n,m}(3,1);  m32(n,m) = SLM123_MM{n,m}(3,2);  m33(n,m) = SLM123_MM{n,m}(3,3);  m34(n,m) = SLM123_MM{n,m}(3,4);
        m41(n,m) = SLM123_MM{n,m}(4,1);  m42(n,m) = SLM123_MM{n,m}(4,2);  m43(n,m) = SLM123_MM{n,m}(4,3);  m44(n,m) = SLM123_MM{n,m}(4,4);
    end
end


SLM123_MM_MM = [ (m11) (m12) (m13) (m14);
                   (m21) (m22) (m23) (m24);
                   (m31) (m32) (m33) (m34);
                   (m41) (m42) (m43) (m44)];

               
%% 画琼斯矩阵
%% slm1
% slm1_J_11=zeros(Size,Size);
% slm1_J_12=zeros(Size,Size);
% slm1_J_21=zeros(Size,Size);
% slm1_J_22=zeros(Size,Size);
% 
% slm1_J_11_real=zeros(Size,Size);
% slm1_J_12_real=zeros(Size,Size);
% slm1_J_21_real=zeros(Size,Size);
% slm1_J_22_real=zeros(Size,Size);
% 
% slm1_J_11_imag=zeros(Size,Size);
% slm1_J_12_imag=zeros(Size,Size);
% slm1_J_21_imag=zeros(Size,Size);
% slm1_J_22_imag=zeros(Size,Size);
% 
% for n = 1:Size
%     for m = 1:Size        
%        
%         slm1_J_11(n,m) = slm1_J{n,m}(1,1);  slm1_J_12(n,m) = slm1_J{n,m}(1,2);  
%         slm1_J_21(n,m) = slm1_J{n,m}(2,1);  slm1_J_22(n,m) = slm1_J{n,m}(2,2);
%        
%     end
% end
% 
% slm1_Jones_matrix_real = [ real(slm1_J_11) real(slm1_J_12); real(slm1_J_21) real(slm1_J_22)];
%                   
% slm1_Jones_matrix_imag = [ imag(slm1_J_11) imag(slm1_J_12); imag(slm1_J_21) imag(slm1_J_22)];
% %% slm2
% slm2_J_11=zeros(Size,Size);
% slm2_J_12=zeros(Size,Size);
% slm2_J_21=zeros(Size,Size);
% slm2_J_22=zeros(Size,Size);
% 
% slm2_J_11_real=zeros(Size,Size);
% slm2_J_12_real=zeros(Size,Size);
% slm2_J_21_real=zeros(Size,Size);
% slm2_J_22_real=zeros(Size,Size);
% 
% slm2_J_11_imag=zeros(Size,Size);
% slm2_J_12_imag=zeros(Size,Size);
% slm2_J_21_imag=zeros(Size,Size);
% slm2_J_22_imag=zeros(Size,Size);
% 
% for n = 1:Size
%     for m = 1:Size        
%        
%         slm2_J_11(n,m) = slm2_J{n,m}(1,1);  slm2_J_12(n,m) = slm2_J{n,m}(1,2);  
%         slm2_J_21(n,m) = slm2_J{n,m}(2,1);  slm2_J_22(n,m) = slm2_J{n,m}(2,2);
%        
%     end
% end
% 
% slm2_Jones_matrix_real = [ real(slm2_J_11) real(slm2_J_12); real(slm2_J_21) real(slm2_J_22)];                  
% slm2_Jones_matrix_imag = [ imag(slm2_J_11) imag(slm2_J_12); imag(slm2_J_21) imag(slm2_J_22)];
% %% slm3
% slm3_J_11=zeros(Size,Size);
% slm3_J_12=zeros(Size,Size);
% slm3_J_21=zeros(Size,Size);
% slm3_J_22=zeros(Size,Size);
% 
% slm3_J_11_real=zeros(Size,Size);
% slm3_J_12_real=zeros(Size,Size);
% slm3_J_21_real=zeros(Size,Size);
% slm3_J_22_real=zeros(Size,Size);
% 
% slm3_J_11_imag=zeros(Size,Size);
% slm3_J_12_imag=zeros(Size,Size);
% slm3_J_21_imag=zeros(Size,Size);
% slm3_J_22_imag=zeros(Size,Size);
% 
% for n = 1:Size
%     for m = 1:Size        
%       
%         slm3_J_11(n,m) = slm3_J{n,m}(1,1);  slm3_J_12(n,m) = slm3_J{n,m}(1,2);  
%         slm3_J_21(n,m) = slm3_J{n,m}(2,1);  slm3_J_22(n,m) = slm3_J{n,m}(2,2);
%         
%     end
% end
% 
% slm3_Jones_matrix_real = [ real(slm3_J_11) real(slm3_J_12); real(slm3_J_21) real(slm3_J_22)];                  
% slm3_Jones_matrix_imag = [ imag(slm3_J_11) imag(slm3_J_12); imag(slm3_J_21) imag(slm3_J_22)];
%% slm123_J_sim
% slm123_J_sim_J_11=zeros(Size,Size);
% slm123_J_sim_J_12=zeros(Size,Size);
% slm123_J_sim_J_21=zeros(Size,Size);
% slm123_J_sim_J_22=zeros(Size,Size);
% 
% slm123_J_sim_J_11_real=zeros(Size,Size);
% slm123_J_sim_J_12_real=zeros(Size,Size);
% slm123_J_sim_J_21_real=zeros(Size,Size);
% slm123_J_sim_J_22_real=zeros(Size,Size);
% 
% slm123_J_sim_J_11_imag=zeros(Size,Size);
% slm123_J_sim_J_12_imag=zeros(Size,Size);
% slm123_J_sim_J_21_imag=zeros(Size,Size);
% slm123_J_sim_J_22_imag=zeros(Size,Size);
% 
% for n = 1:Size
%     for m = 1:Size        
% 
%         slm123_J_sim_J_11(n,m) = slm123_J_sim{n,m}(1,1);  slm123_J_sim_J_12(n,m) = slm123_J_sim{n,m}(1,2);  
%         slm123_J_sim_J_21(n,m) = slm123_J_sim{n,m}(2,1);  slm123_J_sim_J_22(n,m) = slm123_J_sim{n,m}(2,2);
% 
%     end
% end
% 
% slm123_J_sim_Jones_matrix_real = [ real(slm123_J_sim_J_11) real(slm123_J_sim_J_12); real(slm123_J_sim_J_21) real(slm123_J_sim_J_22)];                  
% slm123_J_sim_Jones_matrix_imag = [ imag(slm123_J_sim_J_11) imag(slm123_J_sim_J_12); imag(slm123_J_sim_J_21) imag(slm123_J_sim_J_22)];
%% slm123_J_theory
% slm123_J_theory_J_11=zeros(Size,Size);
% slm123_J_theory_J_12=zeros(Size,Size);
% slm123_J_theory_J_21=zeros(Size,Size);
% slm123_J_theory_J_22=zeros(Size,Size);
% 
% slm123_J_theory_J_11_real=zeros(Size,Size);
% slm123_J_theory_J_12_real=zeros(Size,Size);
% slm123_J_theory_J_21_real=zeros(Size,Size);
% slm123_J_theory_J_22_real=zeros(Size,Size);
% 
% slm123_J_theory_J_11_imag=zeros(Size,Size);
% slm123_J_theory_J_12_imag=zeros(Size,Size);
% slm123_J_theory_J_21_imag=zeros(Size,Size);
% slm123_J_theory_J_22_imag=zeros(Size,Size);
% 
% for n = 1:Size
%     for m = 1:Size        
%         if  R_range(n,m) <= (Size+1)/2
%         slm123_J_theory_J_11(n,m) = slm123_J_theory{n,m}(1,1);  slm123_J_theory_J_12(n,m) = slm123_J_theory{n,m}(1,2);  
%         slm123_J_theory_J_21(n,m) = slm123_J_theory{n,m}(2,1);  slm123_J_theory_J_22(n,m) = slm123_J_theory{n,m}(2,2);
%         end
%     end
% end
% 
% slm123_J_theory_Jones_matrix_real = [ real(slm123_J_theory_J_11) real(slm123_J_theory_J_12); real(slm123_J_theory_J_21) real(slm123_J_theory_J_22)];                  
% slm123_J_theory_Jones_matrix_imag = [ imag(slm123_J_theory_J_11) imag(slm123_J_theory_J_12); imag(slm123_J_theory_J_21) imag(slm123_J_theory_J_22)];
% 
% h10=subplot(4,3,10);
% p10= get(h10, 'pos');
% p10(3) =0.1;p10(4)=0.15;
% set(h10, 'pos', p10);hold on;
% imagesc(slm123_sim_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('SLM-MM');
% axis equal;
% xlim([0 size(slm123_sim_MM,1)]);
% ylim([0 size(slm123_sim_MM,1)]); 
% 
% h11=subplot(4,3,11);
% p11= get(h11, 'pos');
% p11(3) =0.1;p11(4)=0.15;
% set(h11, 'pos', p11);hold on;
% imagesc(slm123_theory_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('SLM-MM—Theory');
% axis equal;
% xlim([0 size(slm123_theory_MM,1)]);
% ylim([0 size(slm123_theory_MM,1)]); 

% h12=subplot(4,3,12);
% p12 = get(h12, 'pos');
% p12(3) =0.1;p12(4)=0.15;
% set(h12,'pos',p12);
% scale4=0.015;
% gap4=0.04;
% fill4=1;
% plot_ellipisoid(S_output,scale4,gap4,fill4);
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Elliptical-retarder-axis-S-output');
% axis equal;

% figure;
% plot_ellipisoid(Final_matrix1);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('sin1');
% figure;
% plot_ellipisoid(Final_matrix2);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('sin2');
% 
% figure;
% plot_ellipisoid(S_output);
Phi1_size = size(phi1, 1);
Name = 'Noise'; % Replace 'ExampleName' with your specific identifier.

% 定义输出目录
output_dir = 'C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\Noisy Patterns\3';

sigma_values = 0:0.05*pi:2*pi;
num_repeats = 50; % 设置执行次数

% 备份 phi1, phi2, phi3 的初始状态
phi1_original = phi1;
phi2_original = phi2;
phi3_original = phi3;

for inner_loop_idx = 1:num_repeats % 外层循环（重复 n 次）
    
    for loop_idx = 1:length(sigma_values) % 内层循环（控制 sigma 变化）
        sigma = sigma_values(loop_idx); % sigma 每次循环从 0 开始（正确）

        % 重新加载原始 phi，防止累积误差
        phi1 = phi1_original;
        phi2 = phi2_original;
        phi3 = phi3_original;
        
        % 更新 phi1, phi2, phi3
        for n = 1:Phi1_size
            for m = 1:Phi1_size
                phi1(n, m) = phi1(n, m) + Phi1_offset;
                phi2(n, m) = phi2(n, m) + Phi2_offset;
                phi3(n, m) = phi3(n, m) + Phi3_offset;
                
                % Wrap values into [0, 2*pi]
                phi1(n, m) = mod(phi1(n, m), 2*pi);
                phi2(n, m) = mod(phi2(n, m), 2*pi);
                phi3(n, m) = mod(phi3(n, m), 2*pi);
            end
        end
        
        % 添加噪声到 phi3
        miu = 0; % 常数值
        % noise_phi1 = miu + sigma * randn(size(phi1));
        % phi1 = phi1 + noise_phi1;
        % noise_phi2 = miu + sigma * randn(size(phi2));
        % phi2 = phi2 + noise_phi2;
        noise_phi3 = miu + sigma * randn(size(phi3));
        phi3 = phi3 + noise_phi3;
        
        % 保存结果（文件名先标 inner_loop_idx，再标 loop_idx）
        save(fullfile(output_dir, ['Phi1_' Name '_' num2str(inner_loop_idx) '_' num2str(loop_idx) '.mat']), 'phi1');
        save(fullfile(output_dir, ['Phi2_' Name '_' num2str(inner_loop_idx) '_' num2str(loop_idx) '.mat']), 'phi2');
        save(fullfile(output_dir, ['Phi3_' Name '_' num2str(inner_loop_idx) '_' num2str(loop_idx) '.mat']), 'phi3');
        
    end
end


%% 分别画slm-Jones、mm、retardance
% figure;
% 
% h1=subplot(4,4,1);
% p1 = get(h1, 'pos');
% p1(3) =0.1;p1(4)=0.15;
% set(h1,'pos',p1);
% imagesc(phi1,[0 2*pi]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm1-phi1');
% axis equal;
% xlim([0 size(phi1,1)]);
% ylim([0 size(phi1,1)]); 
% 
% 
% h2=subplot(4,4,2);
% p2 = get(h2, 'pos');
% p2(3) =0.1;p2(4)=0.15;
% set(h2, 'pos', p2);
% imagesc(slm1_Jones_matrix_real,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm1-Jones-real')
% axis equal;
% xlim([0 size(slm1_Jones_matrix_real,1)]);
% ylim([0 size(slm1_Jones_matrix_real,1)]); 
% 
% 
% h3=subplot(4,4,3);
% p3 = get(h3, 'pos');
% p3(3) =0.1;p3(4)=0.15;
% set(h3, 'pos', p3);
% imagesc(slm1_Jones_matrix_imag,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm1-Jones-imag')
% axis equal;
% xlim([0 size(slm1_Jones_matrix_imag,1)]);
% ylim([0 size(slm1_Jones_matrix_imag,1)]); 
% 
% h4=subplot(4,4,4);
% p4 = get(h4, 'pos');
% p4(3) =0.1;p4(4)=0.15;
% set(h4, 'pos', p4);
% imagesc(slm1_MM,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm1-MM')
% axis equal;
% xlim([0 size(slm1_MM,1)]);
% ylim([0 size(slm1_MM,1)]);
% slm2
% h5=subplot(4,4,5);
% p5 = get(h5, 'pos');
% p5(3) =0.1;p5(4)=0.15;
% set(h5,'pos',p5);
% imagesc(phi2,[0 2*pi]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm2-phi2');
% axis equal;
% xlim([0 size(phi2,1)]);
% ylim([0 size(phi2,1)]); 
% 
% h6=subplot(4,4,6);
% p6 = get(h6, 'pos');
% p6(3) =0.1;p6(4)=0.15;
% set(h6, 'pos', p6);
% imagesc(slm2_Jones_matrix_real,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm2-Jones-real')
% axis equal;
% xlim([0 size(slm2_Jones_matrix_real,1)]);
% ylim([0 size(slm2_Jones_matrix_real,1)]); 
% 
% h7=subplot(4,4,7);
% p7 = get(h7, 'pos');
% p7(3) =0.1;p7(4)=0.15;
% set(h7, 'pos', p7);
% imagesc(slm2_Jones_matrix_imag,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm2-Jones-imag')
% axis equal;
% xlim([0 size(slm2_Jones_matrix_imag,1)]);
% ylim([0 size(slm2_Jones_matrix_imag,1)]); 
% 
% h8=subplot(4,4,8);
% p8 = get(h8, 'pos');
% p8(3) =0.1;p8(4)=0.15;
% set(h8, 'pos', p8);
% imagesc(slm2_MM,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm2-MM')
% axis equal;
% xlim([0 size(slm2_MM,1)]);
% ylim([0 size(slm2_MM,1)]);
% slm3
% h9=subplot(4,4,9);
% p9 = get(h9, 'pos');
% p9(3) =0.1;p9(4)=0.15;
% set(h9,'pos',p9);
% imagesc(phi3,[0 2*pi]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm3-phi3');
% axis equal;
% xlim([0 size(phi3,1)]);
% ylim([0 size(phi3,1)]); 
% 
% h10=subplot(4,4,10);
% p10= get(h10, 'pos');
% p10(3) =0.1;p10(4)=0.15;
% set(h10, 'pos', p10);
% imagesc(slm3_Jones_matrix_real,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm3-Jones-real')
% axis equal;
% xlim([0 size(slm3_Jones_matrix_real,1)]);
% ylim([0 size(slm3_Jones_matrix_real,1)]); 
% 
% h11=subplot(4,4,11);
% p11 = get(h11, 'pos');
% p11(3) =0.1;p11(4)=0.15;
% set(h11, 'pos', p11);
% imagesc(slm3_Jones_matrix_imag,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm3-Jones-imag')
% axis equal;
% xlim([0 size(slm3_Jones_matrix_imag,1)]);
% ylim([0 size(slm3_Jones_matrix_imag,1)]); 
% 
% h12=subplot(4,4,12);
% p12 = get(h12, 'pos');
% p12(3) =0.1;p12(4)=0.15;
% set(h12, 'pos', p12);
% imagesc(slm3_MM,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm3-MM')
% axis equal;
% xlim([0 size(slm3_MM,1)]);
% ylim([0 size(slm3_MM,1)]);
%slm123
% h13=subplot(4,4,13);
% p13 = get(h13, 'pos');
% p13(3) =0.1;p13(4)=0.15;
% set(h13,'pos',p13);
% imagesc(phi123,[0 2*pi]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm123-phi123');
% axis equal;
% xlim([0 size(phi123,1)]);
% ylim([0 size(phi123,1)]); 
% 
% 
% h14=subplot(4,4,14);
% p14 = get(h14, 'pos');
% p14(3) =0.1;p14(4)=0.15;
% set(h14, 'pos', p14);
% imagesc(slm123_J_sim_Jones_matrix_real,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm123-Jones-real')
% axis equal;
% xlim([0 size(slm123_J_sim_Jones_matrix_real,1)]);
% ylim([0 size(slm123_J_sim_Jones_matrix_real,1)]); 

% h15=subplot(4,4,15);
% p15 = get(h15, 'pos');
% p15(3) =0.1;p15(4)=0.15;
% set(h15, 'pos', p15);
% imagesc(slm123_J_sim_Jones_matrix_imag,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm123-Jones-imag')
% axis equal;
% xlim([0 size(slm123_J_sim_Jones_matrix_imag,1)]);
% ylim([0 size(slm123_J_sim_Jones_matrix_imag,1)]); 

% h16=subplot(4,4,16);
% p16 = get(h16, 'pos');
% p16(3) =0.1;p16(4)=0.15;
% set(h16, 'pos', p16);
% imagesc(slm123_sim_MM,[-1 1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm123-MM')
% axis equal;
% xlim([0 size(slm123_sim_MM,1)]);
% ylim([0 size(slm123_sim_MM,1)]);

%% plot 绝对相位
% figure;
% h1=subplot(4,4,1);
% p1 = get(h1, 'pos');
% p1(3) =0.1;p1(4)=0.15;
% set(h1,'pos',p1);
% imagesc(slm1_dp);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm1-dynamic-phase');
% axis equal;
% xlim([0 size(slm1_dp,1)]);
% ylim([0 size(slm1_dp,1)]); 
% 
% 
% h2=subplot(4,4,2);
% p2 = get(h2, 'pos');
% p2(3) =0.1;p2(4)=0.15;
% set(h2, 'pos', p2);
% imagesc(slm2_dp);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm2-dynamic-phase')
% axis equal;
% xlim([0 size(slm2_dp,1)]);
% ylim([0 size(slm2_dp,1)]); 
% 
% 
% h3=subplot(4,4,3);
% p3 = get(h3, 'pos');
% p3(3) =0.1;p3(4)=0.15;
% set(h3, 'pos', p3);
% imagesc(slm3_dp);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm3-dynamic-phase')
% axis equal;
% xlim([0 size(slm3_dp,1)]);
% ylim([0 size(slm3_dp,1)]); 
% 
% h4=subplot(4,4,4);
% p4 = get(h4, 'pos');
% p4(3) =0.1;p4(4)=0.15;
% set(h4, 'pos', p4);
% imagesc(slm123_dp);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('slm123-dynamic-phase')
% axis equal;
% xlim([0 size(slm123_dp,1)]);
% ylim([0 size(slm123_dp,1)]);
% 
% figure;
% subplot(4,2,1);
% imagesc(slm123_J_sim_HWP0_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('SLM3+SLM2+SLM1-MM');
% axis equal;
% xlim([0 size(slm123_J_sim_HWP0_MM,1)]);
% ylim([0 size(slm123_J_sim_HWP0_MM,1)]); 
% 
% 
% subplot(4,2,2);
% imagesc(slm123_J_sim_HWP1_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('SLM3+SLM2+波片（+）+SLM1-MM');
% axis equal;
% xlim([0 size(slm123_J_sim_HWP1_MM,1)]);
% ylim([0 size(slm123_J_sim_HWP1_MM,1)]); 
% 
% subplot(4,2,3);
% imagesc(slm123_J_sim_HWP12_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('SLM3+SLM2+波片（-+）+SLM1-MM');
% axis equal;
% xlim([0 size(slm123_J_sim_HWP12_MM,1)]);
% ylim([0 size(slm123_J_sim_HWP12_MM,1)]); 
% 
% subplot(4,2,4);
% imagesc(slm123_J_sim_HWP123_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('SLM3+波片（-）+SLM2+波片（-+）+SLM1-MM');
% axis equal;
% xlim([0 size(slm123_J_sim_HWP123_MM,1)]);
% ylim([0 size(slm123_J_sim_HWP123_MM,1)]); 
% 
% 
% subplot(4,2,5);
% imagesc(slm123_J_sim_HWP1234_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('SLM3+波片（+-）+SLM2+波片（-+）+SLM1-MM');
% axis equal;
% xlim([0 size(slm123_J_sim_HWP1234_MM,1)]);
% ylim([0 size(slm123_J_sim_HWP1234_MM,1)]); 
% 
% subplot(4,2,6);
% imagesc(slm123_sim_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('SLM3+SLM2(45度)+SLM1-MM');
% axis equal;
% xlim([0 size(slm123_sim_MM,1)]);
% ylim([0 size(slm123_sim_MM,1)]); 



% figure;
% subplot(4,4,1);
% imagesc(J_S4_1_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2-2-1');
% 
% subplot(4,4,2);
% imagesc(J_S4_2_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2-2s-1');
% 
% subplot(4,4,3);
% imagesc(J_S4_3_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2s-2-1');
% 
% subplot(4,4,4);
% imagesc(J_S4_4_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2-2-1');
% 
% subplot(4,4,5);
% imagesc(J_S4_5_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2s-2s-1');
% 
% subplot(4,4,6);
% imagesc(J_S4_6_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2s-2-1');
% 
% subplot(4,4,7);
% imagesc(J_S4_7_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2-2s-1');
% 
% subplot(4,4,8);
% imagesc(J_S4_8_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2s-2s-1');
% 
% subplot(4,4,9);
% imagesc(J_S4_9_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2-2-1s');
% 
% subplot(4,4,10);
% imagesc(J_S4_10_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2-2s-1s');
% 
% subplot(4,4,11);
% imagesc(J_S4_11_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2s-2-1s');
% 
% subplot(4,4,12);
% imagesc(J_S4_12_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2-2-1s');
% 
% subplot(4,4,13);
% imagesc(J_S4_13_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1-2s-2s-1s');
% 
% subplot(4,4,14);
% imagesc(J_S4_14_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2-2s-1s');
% 
% subplot(4,4,15);
% imagesc(J_S4_15_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2s-2-1s');
% 
% subplot(4,4,16);
% imagesc(J_S4_16_MM,[-1,1]);colorbar;colormap('jet');
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('1s-2s-2s-1s');              


%% 单独plot axis 的图
% figure;
% 
% scale3=0.010;
% gap3=0.025;
% fill3=0;
% plot_ellipisoid(Final_matrix1,scale3,gap3,fill3);
% set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold');title('Elliptical-retarder-axis');
% axis equal;

figure;
imagesc(slm123_sim_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('SLM-MM');
axis equal;
xlim([0 size(slm123_sim_MM,1)]);
ylim([0 size(slm123_sim_MM,1)]); 

figure;
imagesc(slm123_theory_MM,[-1,1]);colorbar;colormap('jet');set(gca,'FontSize',20,'linewidth',1,'FontWeight','bold','ydir','reverse','xaxislocation','top');title('SLM-MM—Theory');
axis equal;
xlim([0 size(slm123_theory_MM,1)]);
ylim([0 size(slm123_theory_MM,1)]); 


toc;

% %%%%% Save .mat
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m11.mat', 'm11');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m12.mat', 'm12');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m13.mat', 'm13');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m14.mat', 'm14');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m21.mat', 'm21');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m22.mat', 'm22');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m23.mat', 'm23');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m24.mat', 'm24');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m31.mat', 'm31');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m32.mat', 'm32');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m33.mat', 'm33');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m34.mat', 'm34');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m41.mat', 'm41');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m42.mat', 'm42');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m43.mat', 'm43');
% save('C:\Users\reub0378\OneDrive - Nexus365\Parameter Space Skyrmion\m44.mat', 'm44');