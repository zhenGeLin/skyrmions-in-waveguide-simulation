% Put ellipses in the sphere
function putellipse(S_,col_)
lev = 1.1;  %levitation from sphere surface
s0 = 1;
s1 = S_(1)*lev;
s2 = S_(2)*lev;
s3 = S_(3)*lev;
twochi_temp = asin(s3/sqrt(s1^2+s2^2+s3^2));
twopsi_temp = atan2(s2,s1);
% a = 1;
% b = a*tan(chi);
% assignin('base','b',b)
x = cos(twochi_temp/2);
y = sin(twochi_temp/2);
z = 0;
n = 64;
[X,Y,Z] = ellipsoid(0,0,0,x,y,z,n);
% direction = [0,0,1];
r = 0.08;
coltemp = zeros(size(Z,1),size(Z,2),3);
for i = 1:size(Z,1)
    for j = 1:size(Z,2)
        coltemp(i,j,:) = col_;
    end
end
assignin('base','coltemp',coltemp);
psi_deg = twopsi_temp/2;
%     psi_deg = 0;
R = [cos(psi_deg) -sin(psi_deg) 0;
    sin(psi_deg) cos(psi_deg) 0;
    0 0 1];
coord = [X(:) Y(:) Z(:)];
coord_rotated = coord*R;
assignin('base','cord_rotated',coord_rotated);
assignin('base','cord',coord);
X = reshape(coord_rotated(:,1),n+1,n+1);
Y = reshape(coord_rotated(:,2),n+1,n+1);
Z = reshape(coord_rotated(:,3),n+1,n+1);

assignin('base','s_1',s1)
assignin('base','S_1',S_(1))
s=surf(X*r+s1,Y*r+s2,Z*r+s3,coltemp,'EdgeColor','interp');
%     rotate(s,direction,180,[s1,s2,s3]);
% Change to tangential display
vec_north = [0,0,1];
vec_now = [s1,s2,s3];
direction = cross(vec_north,vec_now);
theta = acosd(dot(vec_north,vec_now)/(norm(vec_north)*norm(vec_now)));
rotate(s,direction,theta,[s1,s2,s3]);
end