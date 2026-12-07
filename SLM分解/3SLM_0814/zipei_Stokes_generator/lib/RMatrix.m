% g Angle of Rotation along x axis
% b Angle of Rotation along y axis
% a Angle of Rotation along z axis
% order: 1 xyz 2 xzy 3 yxz 4 yzx 5 zxy 6 zyx
function [axis,angle] = RMatrix(g,b,a,order)
    Rx = [1,0,0;0,cos(g),-sin(g);0,sin(g),cos(g)];
    Ry = [cos(b),0,sin(b);0,1,0;-sin(b),0,cos(b)];
    Rz = [cos(a),-sin(a),0;sin(a),cos(a),0;0,0,1];
    if order == 1
        RotationMatrix = Rz*Ry*Rx;
    elseif order == 2
        RotationMatrix = Ry*Rz*Rx;
    elseif order == 3
        RotationMatrix = Rz*Rx*Ry;
    elseif order == 4
        RotationMatrix = Rx*Rz*Ry;
    elseif order == 5
        RotationMatrix = Ry*Rx*Rz;
    elseif order == 6
        RotationMatrix = Rx*Ry*Rz;
    else
        error('Order must between 1 to 6')
    end
    axis = [RotationMatrix(3,2)-RotationMatrix(2,3);RotationMatrix(1,3)-RotationMatrix(3,1);RotationMatrix(2,1)-RotationMatrix(1,2)];
    angle = acos((trace(RotationMatrix)-1)/2);
    % Axis cannot be zero
    if sum(axis) < 10^-5
        axis = [1,0,0];
    end
    axis = axis/(sqrt(axis(1)^2+sqrt(axis(2)^2+sqrt(axis(3)^2))));
    
end