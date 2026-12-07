nsurf = 100;        % Must be even to find the equator
nedges = 20;        
n = [nsurf,nedges];

eq = [1 33 77];    % positions on the equator, between 1 to nsurf+1
np = 1;     % an abitary position on north pole, between 1 to nsurf+1
sp = 1;     % an abitary position on south pole, between 1 to nsurf+1


addpath('quiver3D_pub')
for i = 1:2

I = 1;
chivec = linspace(-pi/2,pi/2,n(i)+1);
phivec = linspace(-pi,pi,n(i)+1);
[phi,chi] = meshgrid(phivec,chivec);
p = ones(size(phi));

s0 = I;
s1 = I.*p.*cos(phi).*cos(chi);
s2 = I.*p.*sin(phi).*cos(chi);
s3 = I.*p.*sin(chi);
S = [
    transpose(s1(:));
    transpose(s2(:));
    transpose(s3(:));
    ];
S = reshape(S',n(i)+1,n(i)+1,3);
col = zeros(n(i)+1,n(i)+1,3);
for j = 1:n(i)+1
    for k = 1:n(i)+1
        col(j,k,:) = get_col(S(j,k,:));
    end
end
if i == 1
    figure(1)

    hold on
    surf(s1,s2,s3,col,'Facealpha',0.5,'EdgeColor','none');

    % Put points on the equator
    for ieq = 1:length(eq)
    putpoint(S(nsurf/2+1,eq(ieq),:),squeeze(col(nsurf/2+1,eq(ieq),:))',n(i));
    end
    
    % Put points on poles
    % North
    putpoint(S(1,sp,:),squeeze(col(1,sp,:))',n(i)); % south pole
    putpoint(S(nsurf+1,np,:),squeeze(col(nsurf+1,np,:))',n(i)); % north pole
 
    
    % Plot axis
    fontsize = 16;
    text(1.5,0,0,'$\mathit{S} {_1}$','FontSize',fontsize,'fontname','times','Interpreter','latex')
    text(0,1.5,0,'$\mathit{S} {_2}$','FontSize',fontsize,'fontname','times','Interpreter','latex')
    text(0,0,1.5,'$\mathit{S} {_3}$','FontSize',fontsize,'fontname','times','Interpreter','latex')
    axclr = [0,0,0];
    posArray = zeros(3,3);
    magnitudeArray = zeros(3,3);
    axl = 0.8;
    stemratio = 0.92;
    stemwidth = 0.07;
    stemlength = 0.5;
    conewidth = 1.5;
    
    for iaxis = 1:3
        if iaxis == 1
            posArray(iaxis,:) = [-axl,0,0];
            magnitudeArray(iaxis,:) = [axl*4,0,0];
        end
        if iaxis == 2
            posArray(iaxis,:) = [0,-axl,0];
            magnitudeArray(iaxis,:) = [0,axl*4,0];
        end
        if iaxis == 3
            posArray(iaxis,:) = [0,0,-axl];
            magnitudeArray(iaxis,:) = [0,0,axl*4];
        end
    q = quiver3D(posArray(iaxis,:),...
        magnitudeArray(iaxis,:),axclr,...
        stemratio,stemwidth,stemlength,conewidth);
    end
end
if i == 2
    figure(1)
    surf(s1,s2,s3,col,'FaceColor','none','EdgeColor','interp','Edgealpha',0.7);
    hold off
end

end

figure(1)
axis equal
view([35 30])
axis off
material dull
camlight('headlight')

    function [col_] = get_col(S_)
            h_ = (atan2(S_(2), S_(1))/pi + 1)/2;
            s_ = 1 - (S_(3) > 0).*(abs(S_(3)).^(3/2));
            v_ = 1 - (S_(3) < 0).*(abs(S_(3)).^(3/2));
            col_ = hsv2rgb([h_, s_, v_]);
    end
    function putpoint(S_,col_,n)
        [X,Y,Z] = sphere(n);
        r = 0.08;
        coltemp = zeros(size(Z,1),size(Z,2),3);
        for i = 1:size(Z,1)
            for j = 1:size(Z,2)
                coltemp(i,j,:) = col_;
            end
        end
        assignin('base','coltemp',coltemp);
        surf(X*r+S_(1),Y*r+S_(2),Z*r+S_(3),coltemp,'EdgeColor','none');
%         scatter3(S_(1),S_(2),S_(3),100,col_,'filled');
        
    end