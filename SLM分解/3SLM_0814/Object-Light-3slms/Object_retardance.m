 close all;clc;clear

%% 物的四个斯格明子参数设置
Size=101;% 矩阵大小

order = 1;
R_order = 1;% 半径方向重复,p

Rotate_phi= 0 /180*pi;% 设置旋转角，逆时针方向，整体旋转, y

% 旋转轴
ux=0;
uy=1;
uz=0;

Rotate_Axis =[ux,uy,uz];

Rotate_theta_T = 0 /180*pi;% 


Rotate_theta_R = 0 /180*pi;%


%% 建立角度的map
newMap = containers.Map('UniformValues',false);
Angle1=zeros(Size,Size);

for i=1:Size
    for j=1:Size
        Tag = (ceil((Size+1)/2) - i);
        if  Tag >= 0
            Angle = atan2((-i+((Size+1)/2)),(j-((Size+1)/2)))*180/pi;
            Angle1(i,j)=atan2((-i+((Size+1)/2)),(j-((Size+1)/2)));
        else
            Angle = atan2((-i+((Size+1)/2)),(j-((Size+1)/2)))*180/pi + 360;
            Angle1(i,j)=atan2((-i+((Size+1)/2)),(j-((Size+1)/2)))+2*pi;
        end
         newMap(string(Angle))={};

    end
end

R_range=zeros(Size,Size);


for i=1:Size
    for j=1:Size

        Tag = (ceil((Size+1)/2) - i);
        if  Tag >= 0
             Angle = atan2((-i+ceil((Size+1)/2)),(j-ceil((Size+1)/2)))*180/pi;
        else
            Angle = atan2((-i+ceil((Size+1)/2)),(j-ceil((Size+1)/2)))*180/pi + 360;
        end
        
        Temp1 = newMap(string(Angle));%之前这个key对应的value
        
        R_range(i,j) = sqrt((i-ceil((Size+1)/2))^2+(j-ceil((Size+1)/2))^2);%存储半径
        
        Temp2 = {{i,j,sqrt((i-ceil((Size+1)/2))^2+(j-ceil((Size+1)/2))^2)}};%当前key的value值
        Temp3 = [Temp1,Temp2];%添加新的进去
        
        newMap(string(Angle))= Temp3; %更新key对应的value

    end
end


%%  将key的值按照从小到大的顺序排列,存储在一个为All_Angle的数组里

All_angle=zeros(1,size(newMap,1));

N_theta = size(newMap,1);
for i=1:N_theta
    All_keys = keys(newMap);
    All_angle(1,i) = str2num(cell2mat(All_keys(1,i)));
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
delta_m=zeros(Size,Size);
delta_p=zeros(Size,Size);

for theta_i = 1:N_theta
    
    
    for j=1:length(R_all_sort{1,theta_i})
        
       if  R_range(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) <= (Size+1)/2    
           
        ri = R_all_sort{1,theta_i}{1,j}{1,3}/((Size-1)/2);
        
        alpha1=  All_angle(1,theta_i)/360*2*pi;
        
        beta1=   (pi - ri*pi);
        
        x1 = cos(order*alpha1+Rotate_phi)*sin(R_order*beta1) ;
        y1 = sin(order*alpha1+Rotate_phi)*sin(R_order*beta1) ;
        z1 = cos(R_order*beta1);
        
        
        P_now=[x1;y1;z1];
        
        RotateMatrix_T = [ cos(Rotate_theta_T)+ ux^2*(1-cos(Rotate_theta_T))     ux*uy*(1-cos(Rotate_theta_T))-uz*sin(Rotate_theta_T)  ux*uz*(1-cos(Rotate_theta_T))+uy*sin(Rotate_theta_T);
                         uy*ux*(1-cos(Rotate_theta_T))+uz*sin(Rotate_theta_T)  cos(Rotate_theta_T)+ uy^2*(1-cos(Rotate_theta_T))     uy*uz*(1-cos(Rotate_theta_T))-ux*sin(Rotate_theta_T);
                         uz*ux*(1-cos(Rotate_theta_T))-uy*sin(Rotate_theta_T)  uz*uy*(1-cos(Rotate_theta_T))+ux*sin(Rotate_theta_T)  cos(Rotate_theta_T)+ uz^2*(1-cos(Rotate_theta_T)) ];

        RotateMatrix_R = [ cos(Rotate_theta_R)+ ux^2*(1-cos(Rotate_theta_R))     ux*uy*(1-cos(Rotate_theta_R))-uz*sin(Rotate_theta_R)  ux*uz*(1-cos(Rotate_theta_R))+uy*sin(Rotate_theta_R);
                         uy*ux*(1-cos(Rotate_theta_R))+uz*sin(Rotate_theta_R)  cos(Rotate_theta_R)+ uy^2*(1-cos(Rotate_theta_R))     uy*uz*(1-cos(Rotate_theta_R))-ux*sin(Rotate_theta_R);
                         uz*ux*(1-cos(Rotate_theta_R))-uy*sin(Rotate_theta_R)  uz*uy*(1-cos(Rotate_theta_R))+ux*sin(Rotate_theta_R)  cos(Rotate_theta_R)+ uz^2*(1-cos(Rotate_theta_R)) ];
                     
                     
        P_pre_R=inv(RotateMatrix_R)*P_now;
        
        P_pre_T=inv(RotateMatrix_T)*P_now;
        
        %记录中心位置
        if  R_range(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) <= 0.1
            center = P_pre_R;
        end
        
        



       % 物的斯格明子缪勒矩阵 快轴方向
        delta_m(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = atan2(P_pre_T(2),P_pre_T(1))+pi; %快轴        
       
        % 
        delta_p(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = (pi - acos(P_pre_R(3)));
        
    
       end
    end
    
end


         
for theta_i = 1:N_theta
    
    for j=1:length(R_all_sort{1,theta_i})
        
       
        if  R_range(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) >= (Size-1)/2 
            
            
            if rem(R_order, 2) == 0
                delta_p(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = acos(-center(3)) ;
                
            else
                delta_p(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = acos(center(3)) ;

            end
            

            if mod(Angle1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})*order,2*pi)+pi >= 2*pi
                   delta_m(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = mod(Angle1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})*order,2*pi)+pi-2*pi;
            elseif mod(Angle1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})*order,2*pi)+pi <= 2*pi
                   delta_m(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2}) = mod(Angle1(R_all_sort{1,theta_i}{1,j}{1,1},R_all_sort{1,theta_i}{1,j}{1,2})*order,2*pi)+pi;
            end


         
        end
    end
end

 figure;imagesc(delta_p);colorbar;colormap('jet');title("delta-p")
 figure;imagesc(delta_m);colorbar;colormap('jet');  title("delta-m")
 
save('delta_p.mat','delta_p');
save('delta_m.mat','delta_m');