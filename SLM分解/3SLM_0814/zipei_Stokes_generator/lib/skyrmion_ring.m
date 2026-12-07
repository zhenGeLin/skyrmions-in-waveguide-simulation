%% Function to plot the ring, the ring is upside down and Rotated by pi
function [S,r_in,rr_in,mx_back,my_back,mz_back] = skyrmion_ring(p,m,gamma,RotateAxis,RotateTheta,Beta_Angle,centerup,Nslm,Ringorder,Rout,Ringwidth)
        %% Plot Parameters
        p = p*2*Ringorder;
        R_out = Rout;          % maximum radius
        Beta_Angle = Beta_Angle; % 设置沿着半径方向，球order的增加，往圆心方向加为0，往圆外方向增加设置为1
        % （note:当设置往圆心加的时候，中心是蓝色开始，往圆外加的时候，中心点是红色）
        gamma = gamma+pi;
        %% Plot
        % Rotation Matrix
        u = RotateAxis/sqrt(sum(RotateAxis.^2));      % A unit vector
        RotationMatrix = [cos(RotateTheta)+u(1)^2*(1-cos(RotateTheta)) u(1)*u(2)*(1-cos(RotateTheta))-u(3)*sin(RotateTheta) u(1)*u(3)*(1-cos(RotateTheta))+u(2)*sin(RotateTheta);...
            u(2)*u(1)*(1-cos(RotateTheta))+u(3)*sin(RotateTheta) cos(RotateTheta)+u(2)^2*(1-cos(RotateTheta)) u(2)*u(3)*(1-cos(RotateTheta))-u(1)*sin(RotateTheta);...
            u(3)*u(1)*(1-cos(RotateTheta))-u(2)*sin(RotateTheta) u(3)*u(2)*(1-cos(RotateTheta))+u(1)*sin(RotateTheta) cos(RotateTheta)+u(3)^2*(1-cos(RotateTheta))];

        N = Nslm;    %  number of surfaces
        dd_out = linspace(-1, 1, N);
        [xq_out, yq_out] = meshgrid(dd_out, dd_out);
        [phiq_out,rq_out] = cart2pol(xq_out,yq_out);
%         rq_out = rq_out*Ringorder;
% %         dd_in = linspace(-R_in, R_in, N);
% %         [xq_in, yq_in] = meshgrid(dd_in, dd_in);
% %         [phiq_in,rq_in] = cart2pol(xq_in,yq_in);
        r_in = R_out-R_out/(Ringorder*2);
        r_in = Ringwidth*r_in+(1-Ringwidth)*R_out;
        rr_in = sqrt(xq_out.^2 + yq_out.^2) <= r_in;

        


        xq_ = zeros(size(rq_out,1),size(rq_out,2));
        yq_ = zeros(size(rq_out,1),size(rq_out,2));
        zq_ = zeros(size(rq_out,1),size(rq_out,2));
        rgbq_ = zeros(size(rq_out,1),size(rq_out,2),3);
        mx_ = zeros(size(rq_out,1),size(rq_out,2));
        my_ = zeros(size(rq_out,1),size(rq_out,2));
        mz_ = zeros(size(rq_out,1),size(rq_out,2));
        for i = 1:size(rq_out,1)
            for j = 1:size(rq_out,2)
                x = rq_out(i,j)*cos(phiq_out(i,j));y = rq_out(i,j)*sin(phiq_out(i,j));z = 0; % Plane coordinates
                xq_(i,j) = x; yq_(i,j) = y; zq_(i,j) = z;
                if Beta_Angle == 0
%                     theta = pi-pi*rq_out(i,j)/R_out;
%                     theta = pi-pi*(rq_out(i,j)*Ringwidth+(1-Ringwidth)*R_out)/R_out;    % Angle of the skyrmion centre
                    theta = pi-pi*((rq_out(i,j)-(1-Ringwidth)*R_out)/Ringwidth)/R_out;
                else
%                     theta = pi*rq_out(i,j)/R_out;
%                     theta = pi*(rq_out(i,j)*Ringwidth+(1-Ringwidth)*R_out)/R_out;
                    theta = pi*((rq_out(i,j)-(1-Ringwidth)*R_out)/Ringwidth)/R_out;
                end
                %         theta = pi-theta;
                matrix = RotationMatrix*[cos(m*phiq_out(i,j)+gamma)*sin(p*theta);...
                    sin(m*phiq_out(i,j)+gamma)*sin(p*theta);...
                    centerup*cos(p*theta)];
                mx = matrix(1);my = matrix(2);mz = matrix(3);
                mx_(i,j) = mx; my_(i,j) = my; mz_(i,j) = mz;

                hue1 = (atan2(my,mx)/pi+1)/2;
                hue1 = hue1+0.5;
                hue1(hue1>1) = hue1-1;
                hue2 = 1-10^-15-(mz>0)*(abs(mz)^(3/2)); % So that white is 'greyer'
                hue3 = 1-(mz<0)*(abs(mz)^(3/2));

                rgb = squeeze(hsv2rgb(hue1,hue2,hue3))';
                rgbq_(i,j,:) = rgb;
            end
        end
% 
%         % fill the region inside the ring with S opposite to centre
%         mx_back = -mx_(ceil(N/2),ceil(N/2));
%         my_back = -my_(ceil(N/2),ceil(N/2));
%         mz_back = -mz_(ceil(N/2),ceil(N/2));
%         mx_(rr_in) = -mx_(ceil(N/2),ceil(N/2));
%         my_(rr_in) = -my_(ceil(N/2),ceil(N/2));
%         mz_(rr_in) = -mz_(ceil(N/2),ceil(N/2));


%         % fill the region inside the ring with S opposite to edge
%         mx_back = -mx_(ceil(N/2),1);
%         my_back = -my_(ceil(N/2),1);
%         mz_back = -mz_(ceil(N/2),1);
%         mx_(rr_in) = -mx_(ceil(N/2),1);
%         my_(rr_in) = -my_(ceil(N/2),1);
%         mz_(rr_in) = -mz_(ceil(N/2),1);
% 
%         S = [mx_(:)'; my_(:)'; mz_(:)'];

%         fill the region inside the ring with S equal to inner edge
        xbackindex = int64((r_in+1)*floor(Nslm/2)+1);
        mx_back = mx_(ceil(N/2),xbackindex);
        my_back = my_(ceil(N/2),xbackindex);
        mz_back = mz_(ceil(N/2),xbackindex);
        mx_(rr_in) = mx_(ceil(N/2),xbackindex);
        my_(rr_in) = my_(ceil(N/2),xbackindex);
        mz_(rr_in) = mz_(ceil(N/2),xbackindex);

        S = [mx_(:)'; my_(:)'; mz_(:)'];

end
