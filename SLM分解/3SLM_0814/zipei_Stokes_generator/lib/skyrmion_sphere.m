function skyrmion_sphere(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerwhite,whiteup)
% Create spheres to visualise skyrmion. 
% m=1 starting from 0 degrees (positive x) and rotsate
% anti-clockwisely for m=2 m=3 etc.p in acsending order from top to bottom
figure()
for im = 1:m
    for ip = 1:p
        subplot(p,m,m*p+1-((ip-1)*m+im))      % out - in
%         subplot(p,m,ip*m-im+1) % in - out
        
        titletxt = ['p =' num2str(ip) ' m =' num2str(im)];

        nsurf = 144;        % Must be even to find the equator
        nlat = sqrt(nsurf);      % number of points on latitude
        nlong = sqrt(nsurf);     % number of points on longitude
        viewangle = [0 0];

        xlimit = [-1.5 1.5];
        ylimit = [-1.5 1.5];
        zlimit = [-1.5 1.5];

        np = 1;     % an abitary position on north pole, between 1 to nsurf+1
        sp = 1;     % an abitary position on south pole, between 1 to nsurf+1

        addpath('quiver3D_pub')
        addpath('lib')
        
        


        I = 1;      % uniform I

        chivec = linspace(-pi/2,pi/2,nsurf+1);
        psivec = linspace(-pi,pi,nsurf+1);

        [twopsi,twochi] = meshgrid(psivec,chivec);
        pp = ones(size(twopsi));

        s0 = I;
        s1 = I.*pp.*cos(twopsi).*cos(twochi);
        s2 = I.*pp.*sin(twopsi).*cos(twochi);
        s3 = I.*pp.*sin(twochi);

        % Flip (and rotate) according to p
        if rem(ip,2) == 0   % when p is even     
            xx = s1;
            yy = s2;
            zz = -s3;
%             s3 = -s3;
            thetap = pi;
        else
            xx = s1;
            yy = s2;
            zz = s3;
            thetap = 0;
        end
        

        % original stokes used to plot sphere and store original position
        S_original = [
            transpose(s1(:));
            transpose(s2(:));
            transpose(s3(:));
            ];
        % Rotation due to flip
            R_p = [cos(-thetap),-sin(-thetap),0;sin(-thetap),cos(-thetap),0;0,0,1];
            S_p = R_p*S_original;


        % Rotate according to m
        thetam = (im-1)*2*pi/m+gamma;
        R_m = [cos(-thetam),-sin(-thetam),0;sin(-thetam),cos(-thetam),0;0,0,1];
        S = R_m*S_p;     % Stokes after dealing with both p and m
%         S = S_original;
        % Apply rotation from input
        u = RotateAxis/sqrt(sum(RotateAxis.^2));      % A unit vector
        RotationMatrix = [cos(-RotateTheta)+u(1)^2*(1-cos(-RotateTheta)) u(1)*u(2)*(1-cos(-RotateTheta))-u(3)*sin(-RotateTheta) u(1)*u(3)*(1-cos(-RotateTheta))+u(2)*sin(-RotateTheta);...
            u(2)*u(1)*(1-cos(-RotateTheta))+u(3)*sin(-RotateTheta) cos(-RotateTheta)+u(2)^2*(1-cos(-RotateTheta)) u(2)*u(3)*(1-cos(-RotateTheta))-u(1)*sin(-RotateTheta);...
            u(3)*u(1)*(1-cos(-RotateTheta))-u(2)*sin(-RotateTheta) u(3)*u(2)*(1-cos(-RotateTheta))+u(1)*sin(-RotateTheta) cos(-RotateTheta)+u(3)^2*(1-cos(-RotateTheta))];
        S = RotationMatrix*S;
        %
        S_original = reshape(S_original',nsurf+1,nsurf+1,3);
        S = reshape(S',nsurf+1,nsurf+1,3);
        col = zeros(nsurf+1,nsurf+1,3);
        for j = 1:nsurf+1
            for k = 1:nsurf+1
                col(j,k,:) = get_col(S(j,k,:));
            end
        end
%         %
%             col = flip(col,1);      % black - north - arrow up
%         %

        surf(xx,yy,zz,col,'Facealpha',0.7,'EdgeColor','none');
        hold on
%         % Put quivers on the poles

        %             putquiver(S(1,sp,:)*1.15,squeeze(col(1,sp,:))'); % south pole
        %             putquiver(S(nsurf+1,np,:)*1.15,squeeze(col(nsurf+1,np,:))'); % north pole
%         putquiver(S_original(1,sp,:),S(1,sp,:)*1.15,squeeze(col(1,sp,:))'); % south pole
%         putquiver(S_original(nsurf+1,np,:),S(nsurf+1,np,:)*1.15,squeeze(col(nsurf+1,np,:))'); % north pole
        % Put quivers on other positions
        for ilat = 0:nlat
            for ilong = 0:nlong
                %                     putquiver(S(ilat*nlat+1,ilong*nlong+1,:)*1.15,squeeze(col(ilat*nlat+1,ilong*nlong+1,:))');
                if rem(ip,2) == 0   % when p is even
                    putquiver(S_original((nlat-ilat)*nlat+1,ilong*nlong+1,:),S(ilat*nlat+1,ilong*nlong+1,:)*1.15,squeeze(col(ilat*nlat+1,ilong*nlong+1,:))');
                else                % when p is odd
                    putquiver(S_original(ilat*nlat+1,ilong*nlong+1,:),S(ilat*nlat+1,ilong*nlong+1,:)*1.15,squeeze(col(ilat*nlat+1,ilong*nlong+1,:))');
                end
            end
        end
        % Plot the cut line
        r = 0:0.1:5;
        z = zeros(1,length(r));
        hold on
        plot3(r*cos(thetam),r*sin(thetam),z,'xk')
        hold off
        % axis properties
        axis equal
        axis off
        material dull
        % add light

%         lightangle(viewangle(1),viewangle(2))
%         lightangle(viewangle(1)+180,viewangle(2))




        xlim(xlimit)
        ylim(ylimit)
        zlim(zlimit)
        view(viewangle)
        title(titletxt)

    end
end

    function [col_] = get_col(S_)

            h_ = (atan2(S_(2), S_(1))/pi + 1)/2;
            h_ = h_+0.5;
            h_(h_>1) = h_-1;
            s_ = 1 - (S_(3) > 0).*(abs(S_(3)).^(3/2));
            v_ = 1 - (S_(3) < 0).*(abs(S_(3)).^(3/2));
            h_ = round(h_,5);
            s_ = round(s_,5);
            v_ = round(v_,5);
            col_ = hsv2rgb([h_, s_, v_]);
    end

%
end