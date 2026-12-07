
function [] = plot_ellipisoid(S_,scale_factor,gap,filled)
% close all;
% scale_factor控制大小系数
% gap — 间隔系数
% fill — stokes内部是否填充，1为填充，0为不填充
% S_=S_out_Object;
% scale_factor=0.04;
% gap=0.1;
%  filled=1;


[k,j]=size(S_);

xx1 = (1:j+round(0.05*j));
yy1 = (1:k+round(0.05*k))';

% scale_factor=0.03;
% gap = 0.07

scale1 = k*scale_factor; %缩放比例

dx = xx1(1, 2) - xx1(1, 1);%横坐标两点之间的间距
dy = yy1(2, 1) - yy1(1, 1);%纵坐标两点之间的间距

Nsamp =16;

omegat = (0:0.2:(Nsamp))*(2*pi/Nsamp);

sizes=k;
R_range=zeros(sizes,sizes);

for i=1:sizes
    for j=1:sizes
        R_range(i,j) = sqrt((i-ceil((sizes+1)/2))^2+(j-ceil((sizes+1)/2))^2);%存储半径
    end
end

% 
for n = 1:round(k*gap):k
    for m = 1:round(j*gap):j%越小越密

     %    if  R_range(m,n) <= (sizes+1)/2 && S_{m,n}(1,1) ~= 0         

        
        x0 = xx1(1,m);
        y0 = yy1(n,1);
        
        
        S = S_{n,m};

     

        psi = atan2(S(3), S(2))/2;
%         if psi < 0
%             psi = psi + pi;
%         end
%         
        chi = real(asin(S(4)/S(1))/2);%ellipticity 
        
        delta1= 2*chi;
          
        
        R = [cos(psi), sin(psi); -sin(psi), cos(psi)];%旋转一定的角度
        
        xyp = R*[     
            dx*scale1*cos(chi)*cos(-omegat);
            dy*scale1*sin(chi)*sin(-omegat);
           
            ] + [x0; y0];%画出椭圆
        
                
        Ncols =256;
         
        jet_color = colormap(jet(Ncols));

        color_index= round(255/pi*delta1+128.5);

      
        col = jet_color(color_index, :);

%    
        hold on;
        plot(xyp(1, :), xyp(2, :), 'color', col,'LineWidth',2,'MarkerFaceColor',col);axis ij
        
        if filled==1
        fill(xyp(1, :), xyp(2, :),col,'edgealpha', '0', 'facealpha', '1');
        end

        plot(xyp(1, end), xyp(2, end), '.', 'color', col,'LineWidth',0.2,'MarkerFaceColor',col);axis ij
 
        
  %       end
    end    
    
end
% xlim([-10 110]);
% ylim([-10 110]);
xlim([-round(0.015*j) j+round(0.015*j)]);
ylim([-round(0.015*j) k+round(0.015*k)]);
set(gca, 'Color', 'black');
axis equal;

% xlabel('x');
% ylabel('y');
end
