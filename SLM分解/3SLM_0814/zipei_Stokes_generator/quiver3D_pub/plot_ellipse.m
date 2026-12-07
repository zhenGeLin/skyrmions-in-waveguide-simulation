function plot_ellipse(a,b,cx,cy,cz,angle,color)
%a: width in pixels
%b: height in pixels
%cx: horizontal center
%cy: vertical center
%angle: orientation ellipse in degrees
%color: color code (e.g., 'r' or [0.4 0.5 0.1])

angle=angle/180*pi;

r=0:0.1:2*pi+0.1;
p=[(a*cos(r))' (b*sin(r))'];

alpha=[cos(angle) -sin(angle)
       sin(angle) cos(angle)];
   
 p1=p*alpha;
 
 z =ones(size(p1,1),size(p1,1));
surf(cx+p1(:,1),cy+p1(:,2),z+cz,color,'EdgeColor',color);

 
   
   