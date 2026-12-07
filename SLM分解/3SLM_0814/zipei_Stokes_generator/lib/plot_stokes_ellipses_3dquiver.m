
function [] = plot_stokes_ellipses_3dquiver(h, stokes1, xx1, yy1, varargin)

% set(gcf, 'InvertHardcopy', 'off')

p = inputParser;
addRequired(p, 'h');
addRequired(p, 'stokes1');
addRequired(p, 'xx1');
addRequired(p, 'yy1');
addOptional(p, 'undersamp', 16);
addOptional(p, 'abscolmap', 0);
addOptional(p, 'scale', 1);
addOptional(p, 'cmap', parula(256));
addOptional(p, 'fill', 0);
addOptional(p, 'arrow', []);
addOptional(p, 'arrowsize', 8);
addOptional(p, 'back', [0, 0, 0]);      % background color
addOptional(p, 'linewidth', 1);
addOptional(p, 'hsv', 0);
addOptional(p, 'quiver', 0);
addOptional(p, 'zoffset', .25);
addOptional(p, 'alpha1', 1);
addOptional(p, 'alpha2', 1);
addOptional(p, 'scalebyz', 1);
addOptional(p, 'stemwidth', 2);         % width of arrow
addOptional(p, 'stemlength', 2);         % length of arrow
addOptional(p, 'stemratio', 0.5);       % stem length:arrow length
addOptional(p, 'drawplate', 0);         % Draw a plate or not
addOptional(p, 'platepixels', 10201);   % Pixel number
addOptional(p, 'pixelsize', 40);        % Pixel size
addOptional(p, 'drawellipse',1);      % draw ellipse
addOptional(p, 'camlight',0);           % Number of light sources
addOptional(p, 'transparency',1);
addOptional(p, 'circularsamp',0); % Plate transparency
addOptional(p, 'viewangle',[0 90]); % Angle of view
addOptional(p, 'lattice',0); % keep rr>1 (region outside pupil) when plotting lattice

parse(p, h, stokes1, xx1, yy1, varargin{:});
undersamp = p.Results.undersamp;
scale1 = .45*p.Results.scale;

if p.Results.hsv && norm(p.Results.back) == 0
    back_colour = .92*ones(1, 3);
else
    back_colour = p.Results.back;
end

allclose(size(stokes1, 1), 3);
allclose(size(stokes1, 2), numel(xx1));
allclose(ndims(stokes1), 2);

Ncols = size(p.Results.cmap, 1);

arrow = p.Results.arrow;
if numel(arrow) == 1
    arrow = arrow*ones(1, size(stokes1, 2));
elseif numel(arrow) > 1
    assert(numel(arrow) == size(stokes1, 2));
    arrow = reshape(arrow, 1, size(stokes1, 2));
end
% Compare size of xx and sample
siz1 = size(xx1);
if siz1(1) > undersamp || siz1(2) > undersamp
    siz2 = [min([siz1(1), undersamp]), min([siz1(2), undersamp])];
    
    s1 = reshape(stokes1(1, :), siz1(1), siz1(2));
    s2 = reshape(stokes1(2, :), siz1(1), siz1(2));
    s3 = reshape(stokes1(3, :), siz1(1), siz1(2));
    if p.Results.circularsamp ~=0
        rvec = linspace(0,0.98,p.Results.circularsamp+1);
        %         rvec = cat(2,linspace(-1,0,p.Results.circularsamp),linspace(0,1,p.Results.circularsamp));
        tvec = linspace(-pi,pi,p.Results.circularsamp^2+1);
        [t,r] = meshgrid(tvec,rvec);
        for itvec = 2:p.Results.circularsamp+1
            t_temp = linspace(-pi,pi,p.Results.circularsamp*(itvec-1)+1);
            t(itvec,1:p.Results.circularsamp*(itvec-1)+1) = t_temp;
            t(itvec,p.Results.circularsamp*(itvec-1)+2:length(t)) = 0;
        end
        [xx,yy] = pol2cart(t,r);
        %         assignin('base','xxx',xx);
        %         assignin('base','yyy',yy);
        
    else
        dd1 = linspace(xx1(1, 1), xx1(1, end), siz2(2));    % Number of columns
        dd2 = linspace(yy1(1, 1), yy1(end, 1), siz2(1));    % Number of rows
        [xx, yy] = meshgrid(dd1, dd2);
        assignin('base','xxxxx',xx);
        assignin('base','yyyyy',yy);
    end
    %     dd1 = linspace(xx1(1, 1), xx1(1, end), siz2(2));    % Number of columns
    %     dd2 = linspace(yy1(1, 1), yy1(end, 1), siz2(1));    % Number of rows
    %
    %     [xx, yy] = meshgrid(dd1, dd2);
    
    s1q = interp2(xx1, yy1, s1, xx, yy);
    s2q = interp2(xx1, yy1, s2, xx, yy);
    s3q = interp2(xx1, yy1, s3, xx, yy);
    
    
    if numel(arrow) > 1
        s1 = reshape(arrow, siz1(1), siz1(2));
        arrow = interp2(xx1, yy1, s1, xx, yy);
        arrow = reshape(arrow, 1, numel(arrow));
    end
    
    stokes = [
        transpose(s1q(:));
        transpose(s2q(:));
        transpose(s3q(:));
        ];
    for i=1:size(stokes, 2)
        stokes(:, i) = stokes(:, i)/norm(stokes(:, i));
    end
else
    xx = xx1;
    yy = yy1;
    stokes = stokes1;
end
% % A for loop to work out qpts before sampled
% for ii=1:2
%     if ii == 2
%         xx = xx1;
%         yy = yy1;
%         stokes = stokes1;
%     end
% %
if p.Results.lattice == 0
    mask = (xx.^2 + yy.^2) <= 1;
    mask = and(mask, isfinite(reshape(stokes(1, :), size(mask))));
    mask = and(mask, isfinite(reshape(stokes(2, :), size(mask))));
    mask = and(mask, isfinite(reshape(stokes(3, :), size(mask))));
else
    mask = xx~=inf;
    mask = and(mask, isfinite(reshape(stokes(1, :), size(mask))));
    mask = and(mask, isfinite(reshape(stokes(2, :), size(mask))));
    mask = and(mask, isfinite(reshape(stokes(3, :), size(mask))));
end

Nsamp = 64;                             % number of sample in one ellipse
omegat = (0:(Nsamp - 2))*(2*pi/Nsamp);
omegatfull = (0:(Nsamp - 1))*(2*pi/Nsamp);

% delete(allchild(h));
% axes(h);
% cla(h);

dx = xx(1, 2) - xx(1, 1);
dy = yy(2, 1) - yy(1, 1);
lxx = xx(:);
lyy = yy(:);
heights = p.Results.cmap;
S3min = min(stokes(3, :));
S3max = max(stokes(3, :));
[psi1, chi1] = stokes2psichi(stokes);

qpts = zeros(3, size(stokes, 3));
qheads = zeros(3, size(stokes, 3));
qcolsH = zeros(4, 3*size(stokes, 3), 'uint8');
qcolsT = zeros(4, 2*size(stokes, 3), 'uint8');

% assignin('base','mask',mask)
% Create an array to store colormap
colorarray = zeros(numel(mask),3);
for i=1:numel(mask)
    if mask(i)
        x0 = lxx(i);
        y0 = lyy(i);
        
        S = stokes(:, i);
        assert(all(isfinite(S(:))));
        psi = psi1(i);
        chi = chi1(i);
        
        R = [cos(psi), -sin(psi); sin(psi), cos(psi)];
        col = get_col(S);
        
        colorarray(i,:) = col;  % Store Colormap in the array
        if p.Results.drawellipse == 1
            if p.Results.fill
                if p.Results.circularsamp~=0
                    xpolar = cos(chi);
                    ypolar = sin(chi);
                    zpolar = 0;
                    n=64;
                    [X,Y,Z] = ellipsoid(0,0,0,xpolar,ypolar,zpolar,n);
                    oppositetransformation = 1; % W.I.P
                    if oppositetransformation
                        psi = -psi;
                    end
                    R = [cos(psi) -sin(psi) 0;
                        sin(psi) cos(psi) 0;
                        0 0 1];
                    coord = [X(:) Y(:) Z(:)];
                    coord_rotated = coord*R;
                    X = reshape(coord_rotated(:,1),n+1,n+1);
                    Y = reshape(coord_rotated(:,2),n+1,n+1);
                    Z = reshape(coord_rotated(:,3),n+1,n+1);
                    %                     assignin('base','X',X)
                    %                     assignin('base','Y',Y)
                    %                     assignin('base','Z',Z)
                    hold on
                    colmatrix = zeros(size(X,1),size(X,2),3);
                    for iii = 1:size(X,1)
                        for jjj = 1:size(X,2)
                            colmatrix(iii,jjj,:) = col;
                        end
                    end
                    surf(X*scale1*0.2+x0,Y*scale1*0.2+y0,Z,colmatrix,'EdgeColor','interp');
                    %                     fill(X*scale1*0.2+x0,Y*scale1*0.2+y0,col,'EdgeColor',col);
                    hold off
                    axis off
                else
                    xyp = R*[
                        dx*scale1*cos(chi)*cos(-omegatfull);
                        dy*scale1*sin(chi)*sin(-omegatfull)
                        ] + kron(ones(1, numel(omegatfull)), [x0; y0]);
                    %                 assignin('base','xyp',xyp)
                    hold on;
                    h = fill(xyp(1, :), xyp(2, :), col, ...
                        'LineWidth', p.Results.linewidth, ...
                        'FaceColor', col, ...
                        'EdgeColor', col);
                    hold off;
                    h.EdgeAlpha = p.Results.alpha1;
                    h.FaceAlpha = p.Results.alpha2;
                end
            else
                xyp = R*[
                    dx*scale1*cos(chi)*cos(-omegat);
                    dy*scale1*sin(chi)*sin(-omegat)
                    ] + kron(ones(1, numel(omegat)), [x0; y0]);
                
                hold on;
                h = plot(xyp(1, :), xyp(2, :), 'Color', ...
                    [col, p.Results.alpha1], 'LineWidth', p.Results.linewidth);
                if ~isempty(arrow)
                    xyp = R*[
                        dx*scale1*cos(chi)*cos(-arrow(i));
                        dy*scale1*sin(chi)*sin(-arrow(i))
                        ] + [x0; y0];
                    plot(xyp(1), xyp(2), '.', 'Color', col, 'MarkerSize', ...
                        p.Results.arrowsize);
                end
                hold off;
            end
            axis off
            axis equal
            view(p.Results.viewangle)
        end
        
        qpts(:, i) = [x0; y0; p.Results.zoffset];
        if p.Results.scalebyz ~= 1
            qheads(:, i) = p.Results.scalebyz*abs(S(3))*0.05*S;
        else
            qheads(:, i) = 0.05*S;
        end
        qcolsH(1:3, (1 + 3*(i - 1)):(3*i)) = 255*repmat(col', [1, 3]);  % Dont quite understand
        qcolsT(1:3, (1 + 2*(i - 1)):(2*i)) = 255*repmat(col', [1, 2]);
        
    end
end
% assignin('base','colorarray',colorarray)
% end
% %
% if ii==1
% %


%     h = quiver3(qpts(1, :), qpts(2, :), qpts(3, :), ...
%         qheads(1, :), qheads(2, :), qheads(3, :), ...
%         'ShowArrowHead', 'on', 'AutoScale', 'off', ...
%         'AutoScaleFactor', 1);
warning('off','all')
% Colormap
newcm = custommap(double(qcolsT(1:3,:)')/255,size(qpts,2)); % This can be simpified once I understand why qcolsH look like this
% Record the new colormap
% assignin('base','newcm',newcm)
% assignin('base','qpts',qpts)
% assignin('base','x0',x0)
% assignin('base','y0',y0)
% assignin('base','colorarray',colorarray)
% A for loop to meet the requirement of the function
qpts_quiver = qpts;
% Plot the mathmatica-like plate
surface = 1;       % 1 for surf 0 for cloudscatter
assignin('base','offset',p.Results.zoffset)
if p.Results.drawplate
    axes;
    hold on
    [qpts_unsam,qcolsT_unsam] = calqpts();
    % newcm_unsam = custommap(double(qcolsT_unsam(1:3,:)')/255,size(qpts_unsam,2));
    % Number of scatter points
    numscatters = p.Results.platepixels;
    
    newcm_unsam = custommap(double(qcolsT_unsam(1:3,:)')/255,numscatters);
    
    %     assignin('base','newcm_unsam',newcm_unsam)
    drawplate(qpts_unsam,surface);
    hold off
    set(gca, 'Color', back_colour, 'xcolor', back_colour, 'ycolor', back_colour);
    set(gcf, 'Color' ,back_colour)
    axis off
    axis equal;
    span = 1.05;
    ylim([-span, span]);
    xlim([-span, span]);
    zlim([-0.25,0.5]);
    set(gca, 'XTick', [], 'YTick', []);
    set(gca, 'ZTick', [], 'zcolor', back_colour);
    view(p.Results.viewangle)
end

if p.Results.quiver
    axes;
    hold on;
%     assignin('base','qheads',qheads);
%     assignin('base','qptsquiver',qpts_quiver);
    for i = 1:size(qpts_quiver,2)
        posArray = [qpts_quiver(1, i), qpts_quiver(2, i), qpts_quiver(3, i)];
        magnitudeArray = [qheads(1, i), qheads(2, i), qheads(3, i)];
        q = quiver3D(posArray,...
            magnitudeArray,newcm(i,:),...
            p.Results.stemratio,...
            p.Results.stemwidth,...
            p.Results.stemlength);
    end
    if p.Results.camlight~=0
        for index = 1:p.Results.camlight
            camlight('headlight')
        end
        lighting phong
        %         material shiny
        material dull
    end
    %     qcolsH(4, :) = 255;
    %     qcolsT(4, :) = 255;
    %     set(h.Head, 'ColorBinding', 'interpolated', 'ColorData', qcolsH);
    %     set(h.Tail, 'ColorBinding', 'interpolated', 'ColorData', qcolsT);
    %     set(h.Head, 'LineWidth', 3);
    %     set(h.Tail, 'LineWidth', 1);
    hold off;
    
    set(gca, 'Color', back_colour, 'xcolor', back_colour, 'ycolor', back_colour);
    set(gcf, 'Color' ,back_colour)
    axis equal;
    axis off;
    span = 1.05;
    ylim([-span, span]);
    xlim([-span, span]);
    zlim([-0.25,0.5]);
    set(gca, 'XTick', [], 'YTick', []);
    set(gca, 'ZTick', [], 'zcolor', back_colour);
    view(p.Results.viewangle)
end
% %
% else
% %






    function [col_] = get_col(S_)
        if p.Results.hsv
            h_ = (atan2(S_(2), S_(1))/pi + 1)/2;
            s_ = 1 - 10^(-15) - (S_(3) > 0).*(abs(S_(3)).^(3/2));
            v_ = 1 - (S_(3) < 0).*(abs(S_(3)).^(3/2));
            col_ = hsv2rgb([h_, s_, v_]);
        else
            S3_ = S_(3);
            if p.Results.abscolmap
                colind_ = round(Ncols*(S3_ + 1)/2);
            else
                delta_ = S3max - S3min;
                if delta_ > 1e-6
                    colind_ = round(Ncols*(S3_ - S3min)/delta_);
                else
                    colind_ = round(Ncols/2);
                end
            end
            colind_ = max([1, colind_]);
            colind_ = min([Ncols, colind_]);
            col_ = heights(colind_, :);
        end
        assert(all(isfinite(col_)));
    end
%%% Function to extend cm colormap to m

%%% Function to plot a mathmatica-like circle
    function [s_] = drawplate(s_,surface)
        if surface ~=1
            x = s_(1,:);
            y = s_(2,:);
            z = s_(3,:);
            %
            oldlength = length(x);
            cindex = linspace(1,oldlength,numscatters);
            x = interp1([1:oldlength],x,cindex);
            y = interp1([1:oldlength],y,cindex);
            %         z = (p.Results.zoffset-0.5)*ones(1,length(x));
            z = interp1([1:oldlength],z,cindex);
            %
            % Remove black points
            newcm_unsam1 = newcm_unsam;
            x1 = x;
            y1 = y;
            z1 = z;
            %         for j = size(s_,2):-1:1
            %             if z(j)-1>10^-5 & x(j)-1>10^-5 & z(j)-1>10^-5
            %             newcm_unsam1(j,:) = [];
            %             x1(j) = [];
            %             y1(j) = [];
            %             z1(j) = [];
            %             end
            %         end
            %         mask2 = x1 == 0 & y1 == 0 & z1 == 0;
            mask2 = z~=p.Results.zoffset;
            x1(mask2) = [];
            y1(mask2) = [];
            z1(mask2) = [];
            newcm_unsam1(mask2,:) = [];
            %         newcm_unsam1 = reshape(newcm_unsam1,length(x1),3);
            %         for j = 1:size(newcm_unsam1,1)
            %                 if squeeze(newcm_unsam1(j,:))*squeeze(newcm_unsam1(j,:))' < 0.03
            %                     newcm_unsam1(j,:) = newcm_unsam1(j,:)+[0.1,0.1,0.1];
            %                 end
            %
            %         end
            %         newcm_unsam1=newcm_unsam1+0.2;
            %         newcm_unsam1(newcm_unsam1>1) = 1;
            newcm_unsam1 = newcm_unsam1*0.8+0.2;
            %         assignin('base','x1',x1);
            %         assignin('base','y1',y1);
            %         assignin('base','z1',z1);
            %         assignin('base','x',x);
            %         assignin('base','y',y);
            %         assignin('base','z',z);
            %         assignin('base','newcm_unsam1',newcm_unsam1);
            %                         scatter3(x1,y1,z1-0.5*p.Results.zoffset,p.Results.pixelsize,newcm_unsam1,'filled','MarkerFaceAlpha',p.Results.transparency,'MarkerEdgeAlpha',p.Results.transparency)
            sep = 0.01;
            randx = rand(1,length(x1))*2*sep-sep;
            randy = rand(1,length(x1))*2*sep-sep;
            %         scatter3(x1+randx,y1+randy,z1-0.5*p.Results.zoffset,p.Results.pixelsize,newcm_unsam1,'filled','MarkerFaceAlpha',p.Results.transparency,'MarkerEdgeAlpha',p.Results.transparency)
            
            pcshow([x1'+randx',y1'+randy',z1'-0.5*p.Results.zoffset],newcm_unsam1);
            set(gca, 'Color', back_colour, 'xcolor', back_colour, 'ycolor', back_colour);
            set(gcf, 'Color' ,back_colour)
            axis off
        else
            
            x = s_(1,:);
            y = s_(2,:);
            z = s_(3,:);
            %
            oldlength = length(x);
            cindex = linspace(1,oldlength,numscatters);
            x = interp1([1:oldlength],x,cindex);
            y = interp1([1:oldlength],y,cindex);
            %         z = (p.Results.zoffset-0.5)*ones(1,length(x));
            z = interp1([1:oldlength],z,cindex);
            %         %
            % Remove black points
            newcm_unsam1 = newcm_unsam;
            x1 = x;
            y1 = y;
            z1 = z;
            %         for j = size(s_,2):-1:1
            %             if z(j)-1>10^-5 & x(j)-1>10^-5 & z(j)-1>10^-5
            %             newcm_unsam1(j,:) = [];
            %             x1(j) = [];
            %             y1(j) = [];
            %             z1(j) = [];
            %             end
            %         end
            %         mask2 = x1 == 0 & y1 == 0 & z1 == 0;
            mask2 = z~=p.Results.zoffset;
            x1(mask2) = nan;
            y1(mask2) = nan;
            z1(mask2) = nan;
            %         newcm_unsam1(mask2,:) = nan;
            %         newcm_unsam1 = reshape(newcm_unsam1,length(x1),3);
            %         for j = 1:size(newcm_unsam1,1)
            %                 if squeeze(newcm_unsam1(j,:))*squeeze(newcm_unsam1(j,:))' < 0.03
            %                     newcm_unsam1(j,:) = newcm_unsam1(j,:)+[0.1,0.1,0.1];
            %                 end
            %
            %         end
            
            newcm_unsam1 = newcm_unsam1*0.8+0.2;
%             assignin('base','mask2',mask2);
            
            %         scatter3(x1+randx,y1+randy,z1-0.5*p.Results.zoffset,p.Results.pixelsize,newcm_unsam1,'filled','MarkerFaceAlpha',p.Results.transparency,'MarkerEdgeAlpha',p.Results.transparency)
            x1 = reshape(x1,floor(sqrt(length(x1))),length(x1)/floor(sqrt(length(x1))));
            y1 = reshape(y1,floor(sqrt(length(y1))),length(y1)/floor(sqrt(length(y1))));
            z1 = reshape(z1,floor(sqrt(length(z1))),length(z1)/floor(sqrt(length(z1))));
%             assignin('base','newcm_unsam1',newcm_unsam1);
            newcm_unsam1 = reshape(newcm_unsam1,sqrt(size(newcm_unsam1,1)),sqrt(size(newcm_unsam1,1)),3);
%             assignin('base','x1',x1);
%             assignin('base','y1',y1);
%             assignin('base','z1',z1);
%             assignin('base','x',x);
%             assignin('base','y',y);
%             assignin('base','z',z);
            %         assignin('base','newcm_unsam1',newcm_unsam1);
            %         pcshow([x1'+randx',y1'+randy',z1'-0.5*p.Results.zoffset],newcm_unsam1);
            surf(x1,y1,z1-0.5*p.Results.zoffset,newcm_unsam1,'EdgeColor','none','FaceColor','interp');
            %         scatter3(x1,y1,z1-0.5*p.Results.zoffset,p.Results.pixelsize,newcm_unsam1,'filled','MarkerFaceAlpha',p.Results.transparency,'MarkerEdgeAlpha',p.Results.transparency)
            
            
        end
        
        
        %         %
        %                 xv = linspace(min(x1), max(x1), 100);
        %                 yv = linspace(min(y1), max(y1), 100);
        %                 [X,Y] = meshgrid(xv, yv);
        %                 Z = griddata(x1,y1,z1-0.5*p.Results.zoffset,X,Y);
        %                 newcmforsurf = reshape(custommap(newcm_unsam1,length(X(:))),size(X,1),size(X,2),3);
        %                 assignin('base','newcmforsurf',newcmforsurf)
        %                 surf(X, Y, Z,newcmforsurf);
        %         %
        
    end
%%% Function to calculate unsampled qpts
    function [qpts_unsam,qcolsT_unsam] = calqpts()
        xx = xx1;
        yy = yy1;
        stokes = stokes1;
        mask = (xx.^2 + yy.^2) <= 1;
        mask = and(mask, isfinite(reshape(stokes(1, :), size(mask))));
        mask = and(mask, isfinite(reshape(stokes(2, :), size(mask))));
        mask = and(mask, isfinite(reshape(stokes(3, :), size(mask))));
        
        %         Nsamp = 16;                             % number of sample in one ellipse
        %         omegat = (0:(Nsamp - 2))*(2*pi/Nsamp);
        %         omegatfull = (0:(Nsamp - 1))*(2*pi/Nsamp);
        
        %         % delete(allchild(h));
        %         axes(h);
        %         cla(h);
        
        %         dx = xx(1, 2) - xx(1, 1);
        %         dy = yy(2, 1) - yy(1, 1);
        lxx = xx(:);
        lyy = yy(:);
        %         heights = p.Results.cmap;
        %         S3min = min(stokes(3, :));
        %         S3max = max(stokes(3, :));
        %         [psi1, chi1] = stokes2psichi(stokes);
        
        qpts = zeros(3, size(stokes, 2));
%         assignin('base','qpts',qpts);
        %             qheads = zeros(3, size(stokes, 3));
        %             qcolsH = zeros(4, 3*size(stokes, 3), 'uint8');
        qcolsT = zeros(4, 2*size(stokes, 2), 'uint8');
        
        % Create an array to store colormap
        colorarray = zeros(numel(mask),3);
        for i=1:numel(mask)
            if mask(i)
                x0 = lxx(i);
                y0 = lyy(i);
                
                S = stokes(:, i);
                %                 assert(all(isfinite(S(:))));
                %                 psi = psi1(i);
                %                 chi = chi1(i);
                %
                %                 R = [cos(psi), -sin(psi); sin(psi), cos(psi)];
                col = get_col(S);
                %                 colorarray(i,:) = col;  % Store Colormap in the array
                %                 if p.Results.fill
                %                     xyp = R*[
                %                         dx*scale1*cos(chi)*cos(-omegatfull);
                %                         dy*scale1*sin(chi)*sin(-omegatfull)
                %                         ] + kron(ones(1, numel(omegatfull)), [x0; y0]);
                %
                %                     hold on;
                %                     h = fill(xyp(1, :), xyp(2, :), col, ...
                %                         'LineWidth', p.Results.linewidth, ...
                %                         'FaceColor', col, ...
                %                         'EdgeColor', col);
                %                     hold off;
                %                     h.EdgeAlpha = p.Results.alpha1;
                %                     h.FaceAlpha = p.Results.alpha2;
                %                 else
                %                     xyp = R*[
                %                         dx*scale1*cos(chi)*cos(-omegat);
                %                         dy*scale1*sin(chi)*sin(-omegat)
                %                         ] + kron(ones(1, numel(omegat)), [x0; y0]);
                %
                %                     hold on;
                %                     h = plot(xyp(1, :), xyp(2, :), 'Color', ...
                %                         [col, p.Results.alpha1], 'LineWidth', p.Results.linewidth);
                %                     if ~isempty(arrow)
                %                         xyp = R*[
                %                             dx*scale1*cos(chi)*cos(-arrow(i));
                %                             dy*scale1*sin(chi)*sin(-arrow(i))
                %                             ] + [x0; y0];
                %                         plot(xyp(1), xyp(2), '.', 'Color', col, 'MarkerSize', ...
                %                             p.Results.arrowsize);
                %                     end
                %                     hold off;
                %                 end
                
                qpts(:, i) = [x0; y0; p.Results.zoffset];
                %                     if p.Results.scalebyz ~= 1
                %                         qheads(:, i) = p.Results.scalebyz*abs(S(3))*0.05*S;
                %                     else
                %                         qheads(:, i) = 0.05*S;
                %                     end
                %                     qcolsH(1:3, (1 + 3*(i - 1)):(3*i)) = 255*repmat(col', [1, 3]);  % Dont quite understand
                qcolsT(1:3, (1 + 2*(i - 1)):(2*i)) = 255*repmat(col', [1, 2]);
                
            end
        end
        qpts_unsam = qpts;
        qcolsT_unsam = qcolsT;
%         assignin('base','qpts_unsam',qpts_unsam)
        
    end
end

