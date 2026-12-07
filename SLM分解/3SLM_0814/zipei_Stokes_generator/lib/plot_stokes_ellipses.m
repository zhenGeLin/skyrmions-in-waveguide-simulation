
function [] = plot_stokes_ellipses(h, stokes1, xx1, yy1, varargin)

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
addOptional(p, 'back', [0, 0, 0]);      
addOptional(p, 'linewidth', 1);         
addOptional(p, 'hsv', 0);
addOptional(p, 'quiver', 0);
addOptional(p, 'zoffset', .2);
addOptional(p, 'alpha1', 1);
addOptional(p, 'alpha2', 1);
addOptional(p, 'scalebyz', 1);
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
siz1 = size(xx1);
if siz1(1) > undersamp || siz1(2) > undersamp
    siz2 = [min([siz1(1), undersamp]), min([siz1(2), undersamp])];
    
    s1 = reshape(stokes1(1, :), siz1(1), siz1(2));
    s2 = reshape(stokes1(2, :), siz1(1), siz1(2));
    s3 = reshape(stokes1(3, :), siz1(1), siz1(2));
    
    dd1 = linspace(xx1(1, 1), xx1(1, end), siz2(2));    
    dd2 = linspace(yy1(1, 1), yy1(end, 1), siz2(1));    

    [xx, yy] = meshgrid(dd1, dd2);
    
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

mask = (xx.^2 + yy.^2) <= 1;
mask = and(mask, isfinite(reshape(stokes(1, :), size(mask))));
mask = and(mask, isfinite(reshape(stokes(2, :), size(mask))));
mask = and(mask, isfinite(reshape(stokes(3, :), size(mask))));

Nsamp = 16;
omegat = (0:(Nsamp - 2))*(2*pi/Nsamp);
omegatfull = (0:(Nsamp - 1))*(2*pi/Nsamp);

% delete(allchild(h));
axes(h);
cla(h);

dx = xx(1, 2) - xx(1, 1);
dy = yy(2, 1) - yy(1, 1);
lxx = xx(:);
lyy = yy(:);
heights = p.Results.cmap;
S3min = min(stokes(3, :));
S3max = max(stokes(3, :));
[psi1, chi1] = stokes2psichi(stokes);
if p.Results.quiver
    qpts = zeros(3, size(stokes, 3));
    qheads = zeros(3, size(stokes, 3));
    qcolsH = zeros(4, 3*size(stokes, 3), 'uint8');
    qcolsT = zeros(4, 2*size(stokes, 3), 'uint8');
end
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
        if p.Results.fill
            xyp = R*[
                dx*scale1*cos(chi)*cos(-omegatfull);
                dy*scale1*sin(chi)*sin(-omegatfull)
                ] + kron(ones(1, numel(omegatfull)), [x0; y0]);
            
            hold on;
            h = fill(xyp(1, :), xyp(2, :), col, ...
                'LineWidth', p.Results.linewidth, ...
                'FaceColor', col, ...
                'EdgeColor', col);
            hold off;
            h.EdgeAlpha = p.Results.alpha1;
            h.FaceAlpha = p.Results.alpha2;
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
        if p.Results.quiver
            qpts(:, i) = [x0; y0; p.Results.zoffset];
            if p.Results.scalebyz ~= 1
                qheads(:, i) = p.Results.scalebyz*abs(S(3))*0.05*S;
            else
                qheads(:, i) = 0.05*S;
            end
            qcolsH(1:3, (1 + 3*(i - 1)):(3*i)) = 255*repmat(col', [1, 3]);
            qcolsT(1:3, (1 + 2*(i - 1)):(2*i)) = 255*repmat(col', [1, 2]);
        end
    end
end

if p.Results.quiver
    hold on;
    h = quiver3(qpts(1, :), qpts(2, :), qpts(3, :), ...
        qheads(1, :), qheads(2, :), qheads(3, :), ...
        'ShowArrowHead', 'on', 'AutoScale', 'off', ...
        'AutoScaleFactor', 1);
    qcolsH(4, :) = 255;
    qcolsT(4, :) = 255;
    set(h.Head, 'ColorBinding', 'interpolated', 'ColorData', qcolsH);
    set(h.Tail, 'ColorBinding', 'interpolated', 'ColorData', qcolsT);
    set(h.Head, 'LineWidth', 3);
    set(h.Tail, 'LineWidth', 1);
    hold off;
end
set(gca, 'Color', back_colour, 'xcolor', back_colour, 'ycolor', back_colour);
axis equal;
span = 1.05;
ylim([-span, span]);
xlim([-span, span]);
set(gca, 'XTick', [], 'YTick', []);
if p.Results.quiver
    set(gca, 'ZTick', [], 'zcolor', back_colour);
end

    function [col_] = get_col(S_)
        if p.Results.hsv
            h_ = (atan2(S_(2), S_(1))/pi + 1)/2;
            s_ = 1 - (S_(3) > 0).*(abs(S_(3)).^(3/2));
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
end
