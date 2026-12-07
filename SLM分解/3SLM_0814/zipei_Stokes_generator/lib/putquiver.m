% Put quivers in the sphere
function putquiver(position,S_,col_)
%         [X,Y,Z] = sphere(n);
%         r = 0.08;
%         coltemp = zeros(size(Z,1),size(Z,2),3);
%         for i = 1:size(Z,1)
%             for j = 1:size(Z,2)
%                 coltemp(i,j,:) = col_;
%             end
%         end
stemratio = 0.3;
stemwidth = 0.5;
stemlength = 0.3;
conewidth = 1;
posArray = [position(1),position(2),position(3)];
magnitudeArray = [S_(1),S_(2),S_(3)];
quiver3D(posArray,magnitudeArray,col_,stemratio,stemwidth,stemlength,conewidth);
end
