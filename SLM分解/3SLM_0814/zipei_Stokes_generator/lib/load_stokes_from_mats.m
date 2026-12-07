
function [xx, yy, stokes] = load_stokes_from_mats(s0, s1, s2, s3, Sin, plot,filter, singularityfilter)
    % Default setting of optional parameters
    if nargin<8
        singularityfilter = 0;
    end
    if nargin<7
        filter = 0;
    end
    if nargin<6
        plot = 1;
    end

    
Sin = Sin(:)/norm(Sin(:));
assert(numel(Sin) == 3);

s0 = parse(s0);
s1 = parse(s1);
s2 = parse(s2);
s3 = parse(s3);

s0 = double(s0);     % s0 was logic

% Filter out noise

if filter
neibrpts = 9;
s1 = medfilt1(s1,neibrpts);
s2 = medfilt1(s2,neibrpts);
s3 = medfilt1(s3,neibrpts);
end

if singularityfilter
% set filter to mid point
% neibrpts = 2;
% mid = [ceil(size(s1,1)/2),ceil(size(s1,2)/2)];
% x = mid(1)-neibrpts:mid(1)+neibrpts;
% y = mid(2)-neibrpts:mid(2)+neibrpts;
% v1 = s1(mid(1)-neibrpts:mid(1)+neibrots,mid(2)-neibrpts:mid(2)+neibrpts);
% s1(mid(1),mid(2)) = interp2
% s2(mid(1),mid(2)) = 
% s3(mid(1),mid(2)) = 

neibrpts = 9;
s1_filted = medfilt1(s1,neibrpts);
s2_filted = medfilt1(s2,neibrpts);
s3_filted = medfilt1(s3,neibrpts);
mid = [ceil(size(s1,1)/2),ceil(size(s1,2)/2)];
s1(mid(1),mid(2)) = s1_filted(mid(1),mid(2));
s2(mid(1),mid(2)) = s2_filted(mid(1),mid(2));
s3(mid(1),mid(2)) = s3_filted(mid(1),mid(2));

end

allclose(numel(s0), numel(s1));
allclose(numel(s0), numel(s2));
allclose(numel(s0), numel(s3));
N = sqrt(numel(s0));

dd = linspace(-1, 1, N);
[xx, yy] = meshgrid(dd, dd);
rr = sqrt(xx.^2 + yy.^2) < 1;       
% rr = sqrt(xx.^2 + yy.^2) <= 1;       % Tried to modified to <= but causes 4 NAN

mm = 2;
nn = 3;


S = [s1'; s2'; s3'];
S = S./kron(s0', ones(3, 1));
p = sqrt(sum(S.^2));

assignin('base','S',S)
assignin('base','p',p)

if plot ==1
sfigure(98);
subplot(mm, nn, 1);
plot1(s0, 's0');
subplot(mm, nn, 2);
plot1(s1, 's1');
subplot(mm, nn, 3);
plot1(s2, 's2');
subplot(mm, nn, 4);
plot1(s3, 's3');
subplot(mm, nn, 5);
plot1(p, 'p');
end
stokes = S./p;
stokes(:, ~rr) = nan;
tmp = stokes(:, rr);

% allclose(sqrt(sum(tmp.^2)), ones(1, size(tmp, 2)));

    function [s_] = parse(s_)
        s_ = load_mycmap(s_);
        s_ = s_(:);
    end
    function [s_] = plot1(s_, t_)
        q_ = reshape(s_, N, N);
        q_(~rr) = nan;
        imagesc(q_); axis image; colorbar(); title(t_);
    end
end
