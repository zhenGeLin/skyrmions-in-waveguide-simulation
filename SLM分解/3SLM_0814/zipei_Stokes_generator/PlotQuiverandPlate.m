tic

clear all;
close all;
clc;

restoredefaultpath();
addpath('mshwfs');
addpath('lib');
addpath('quiver3D_pub') % Add 3d quiver plot function

select_colormaps;

Sin = [0; 0; 1];


% Manipulate folders
% All data is in the path 'dataprocessing/date/object/polarisation'
date = sprintf('20220324');
% date = sprintf('20220324');
% The following lines specify the file location
nobj = 1;       % number of objects
npol = 2;       % number of incidence polarisations
% ncopy = [32 16];% number of Copy for each file
ncopy = [1 0];

% 1: if we scan across ALL the files for example there is folder 1 with
% subfolders 1_1, 1_2 and 1_3, nobj = 1, npol = 3, ncopy = [x, y, z] where
% x y z are number of copies in each folder.
%
% 2: if we are looking at individual 1_1 - Copy(1) we set nobj to be 1,
% npol to be 1 and ncopy to be 1.
%
% 3: If we look at 1_2 - Copy(16) set nobj to be 1, set npol to be 2
% (indicating maximum number of folders), set ncopy to [0 16] in order to
% skip folder 1_1, then in the loop section set icopy to be icopy = 16.



new = 1;        % A new way of naming (20220324) set to 0 for (20211205)
huecmap = 1;    % Switch to hue colormap, default colormap is selected in 'select_colormap.m'

filter = 0;          % Apply Gaussian filter
singularityfilter = 1; % Filt the singularity point
viewangle = [0 30];

%% Loop
count = 0;      % count number of iteration
f = waitbar(0,'Initialising...','Name','Please wait...','Position', [441 100 270 56.2500]);    % waitbar
f.Children.Title.Interpreter = 'none';
if new
    for iobj = 1:nobj
        for ipol = 1:npol
            for icopy = 1:ncopy(ipol)
                %% Import data
                obj = sprintf('%d',iobj);
                pol = sprintf('%d_%d',iobj,ipol);
                copy = sprintf('%s - Copy (%d)',pol,icopy);
                count = count+1;
                paths0 = sprintf('dataprocessing/%s/%s/%s/%s/A.mat',date,obj,pol,copy);
                paths1 = sprintf('dataprocessing/%s/%s/%s/%s/B.mat',date,obj,pol,copy);
                paths2 = sprintf('dataprocessing/%s/%s/%s/%s/C.mat',date,obj,pol,copy);
                paths3 = sprintf('dataprocessing/%s/%s/%s/%s/D.mat',date,obj,pol,copy);

                plot = 0;
                [xx, yy, stokes] = load_stokes_from_mats( ...
                    paths0, ...
                    paths1, ...
                    paths2, ...
                    paths3, ...
                    Sin,plot,filter,singularityfilter);

                phi = 2*xx;
                Skyrmion_number = skyrm_numb(stokes);

                % Plot and store figures in the path
                % 'dataprocessing/date/object/polarisation/{quiver,plate,qandp}'
                %% Quiver Only
                sfigure(1)
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Ploting Quiver %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                clf();
                h1 = axes;
                axis off
                plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 16, ...
                    'scale', ellipses.scale, ...
                    'back', [1,1,1], ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, 'fill', 1, ...
                    'hsv', huecmap, ...
                    'quiver', 1, ...
                    'stemratio',0.3,...     % Stem length:Arrow length
                    'stemwidth', 5, ...     % width of arrow
                    'stemlength',2.5,...      % length of arrow
                    'zoffset', 0,...
                    'drawplate',0,...       % Draw a plate
                    'pixelsize',20,...      % Size of each pixel
                    'transparency',0.3,...       % Plate transpanrency
                    'drawellipse',0,...     % Remove ellipse
                    'circularsamp',6,...     % Circular sampling
                    'camlight',3,...          % Number of light sources
                    'viewangle',viewangle);     % view angle
                %             view(viewangle);
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Saving Quiver %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                q = figure(1);
                title('Skyrmion number:', Skyrmion_number)
                quiverfigure = sprintf('dataprocessing/%s/%s/%s/%s/Quiver%s.fig',date,obj,pol,copy,copy);
                savefig(q,quiverfigure,'compact')
                close(q);
                %% Plate Only
                sfigure(2)
                count = count+1;
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Ploting Plate %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                clf();
                h1 = axes;
                axis off
                plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 16, ...
                    'scale', ellipses.scale, ...
                    'back', [1,1,1], ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, 'fill', 1, ...
                    'hsv', huecmap, ...
                    'quiver', 0, ...
                    'stemratio',0.3,...     % Stem length:Arrow length
                    'stemwidth', 5, ...     % width of arrow
                    'stemlength',2.5,...      % length of arrow
                    'zoffset', 0.25,...     % Whenever plot a plate there should be a z offset to remove black points
                    'drawplate',1,...       % Draw a plate
                    'platepixels',10201,...  % Number of pixels in a plate default 10201
                    'pixelsize',20,...      % Size of each pixel
                    'transparency',0.3,...       % Plate transpanrency
                    'drawellipse',0,...     % Remove ellipse
                    'circularsamp',6,...     % Circular sampling
                    'camlight',3,...          % Number of light sources
                    'viewangle',viewangle);     % view angle
                %             view(viewangle);
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Saving Plate %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                p = figure(2);
                title('Skyrmion number:', Skyrmion_number)
                platefigure = sprintf('dataprocessing/%s/%s/%s/%s/Plate%s.fig',date,obj,pol,copy,copy);
                savefig(p,platefigure,'compact')
                close(p);
                %% Quiver and Plate
                sfigure(3)
                count = count+1;
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Ploting QandP %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                clf();
                h1 = axes;
                axis off
                plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 16, ...
                    'scale', ellipses.scale, ...
                    'back', [1,1,1], ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, 'fill', 1, ...
                    'hsv', huecmap, ...
                    'quiver', 1, ...
                    'stemratio',0.3,...     % Stem length:Arrow length
                    'stemwidth', 5, ...     % width of arrow
                    'stemlength',2.5,...      % length of arrow
                    'zoffset', 0.25,...
                    'drawplate',1,...       % Draw a plate
                    'platepixels',10201,...  % Number of pixels in a plate default 10201
                    'pixelsize',20,...      % Size of each pixel
                    'transparency',0.3,...       % Plate transpanrency
                    'drawellipse',0,...     % Remove ellipse
                    'circularsamp',6,...     % Circular sampling
                    'camlight',3,...          % Number of light sources
                    'viewangle',viewangle);     % view angle
                %             view(viewangle);
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Saving QandP %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                qp = figure(3);
                title('Skyrmion number:', Skyrmion_number)
                qandpfigure = sprintf('dataprocessing/%s/%s/%s/%s/QandP%s.fig',date,obj,pol,copy,copy);
                savefig(qp,qandpfigure,'compact')
                close(qp)

                %% Stokes
                sfigure(4)
                count = count+1;
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Ploting Ellipse %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                clf();
                h1 = axes;
                axis off
                plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 17, ...
                    'scale', ellipses.scale, ...
                    'back', [1,1,1], ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, ...
                    'fill', 1, ...
                    'hsv', huecmap, ...
                    'quiver', 0, ...
                    'stemratio',0.3,...     % Stem length:Arrow length
                    'stemwidth', 5, ...     % width of arrow
                    'stemlength',2.5,...      % length of arrow
                    'zoffset', 0.25,...
                    'drawplate',0,...       % Draw a plate
                    'pixelsize',20,...      % Size of each pixel
                    'transparency',0.3,...       % Plate transpanrency
                    'drawellipse',1,...     % Remove ellipse
                    'circularsamp',6,...     % Circular sampling
                    'camlight',3,...          % Number of light sources
                    'viewangle',viewangle);     % view angle
                %             view(viewangle);
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Saving Ellipse %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,copy,floor(toc)))
                qp = figure(4);
                title('Skyrmion number:', Skyrmion_number)
                qandpfigure = sprintf('dataprocessing/%s/%s/%s/%s/Ellipse%s.fig',date,obj,pol,copy,copy);
                savefig(qp,qandpfigure,'compact')
                close(qp)

                %% 3D plot & scaling by RC/LC
                sfigure(5)
                title('Skyrmion number:', Skyrmion_number)
                count = count+1;
                waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Ploting XY quiver %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,pol,floor(toc)))
                clf();
                axis off
                h1 = subplot(1, 2, 1);
                plot_stokes_ellipses(h1, stokes, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 32, ...
                    'scale', ellipses.scale, ...
                    'back', ellipses.back, ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, 'fill', 1, ...
                    'hsv', 0, ...
                    'quiver', 1, ...
                    'scalebyz', 10, ...
                    'zoffset', 1);
                view(-20, 10);
                h1 = subplot(1, 2, 2);
                plot_stokes_ellipses(h1, stokes, xx, yy, ...
                    'abscolmap', ellipses.abscolmap, ...
                    'undersamp', 32, ...
                    'scale', ellipses.scale, ...
                    'back', ellipses.back, ...
                    'linewidth', ellipses.linewidth, ...
                    'cmap', cm.ellip, 'fill', 1, ...
                    'hsv', 1, ...
                    'quiver', 1, ...
                    'scalebyz',10, ...
                    'zoffset', 1);
                view(-20, 10);
                waitbar(count/(nobj*sum(ncopy)*5),f,sprintf('Step %d/%d: Saving XY quiver %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,pol,floor(toc)))
                xy = figure(5);
                title('Skyrmion number:', Skyrmion_number)
                XYquiverfigure = sprintf('dataprocessing/%s/%s/%s/%s/XYquiver%s.fig',date,obj,pol,copy,copy);
                savefig(xy,XYquiverfigure,'compact')
                close(xy)

            end
        end
    end
else
    for iobj = 1:nobj
        for ipol = 1:npol
            %% Import data
            obj = sprintf('%d',iobj);
            pol = sprintf('%d_%d',iobj,ipol);
            count = count+1;
            paths0 = sprintf('dataprocessing/%s/%s/%s/A.mat',date,obj,pol);
            paths1 = sprintf('dataprocessing/%s/%s/%s/B.mat',date,obj,pol);
            paths2 = sprintf('dataprocessing/%s/%s/%s/C.mat',date,obj,pol);
            paths3 = sprintf('dataprocessing/%s/%s/%s/D.mat',date,obj,pol);

            plot = 0;
            [xx, yy, stokes] = load_stokes_from_mats( ...
                paths0, ...
                paths1, ...
                paths2, ...
                paths3, ...
                Sin,plot,filter);

            phi = 2*xx;
            Skyrmion_number(iobj,ipol) = skyrm_num(stokes,xx);
            % Plot and store figures in the path
            % 'dataprocessing/date/object/polarisation/{quiver,plate,qandp}'
            %% Quiver Only
            sfigure(1)
            waitbar(count/(nobj *sum(ncopy)*5),f,sprintf('Step %d/%d: Ploting Quiver %s ... Time elapsed: %d sec',count,nobj *sum(ncopy)*5,pol,floor(toc)))
            clf();
            h1 = axes;
            axis off
            plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                'abscolmap', ellipses.abscolmap, ...
                'undersamp', 16, ...
                'scale', ellipses.scale, ...
                'back', [1,1,1], ...
                'linewidth', ellipses.linewidth, ...
                'cmap', cm.ellip, 'fill', 1, ...
                'hsv', huecmap, ...
                'quiver', 1, ...
                'stemratio',0.3,...     % Stem length:Arrow length
                'stemwidth', 5, ...     % width of arrow
                'stemlength',2.5,...      % length of arrow
                'zoffset', 0,...
                'drawplate',0,...       % Draw a plate
                'pixelsize',20,...      % Size of each pixel
                'transparency',0.3,...       % Plate transpanrency
                'drawellipse',0,...     % Remove ellipse
                'circularsamp',6,...     % Circular sampling
                'camlight',3,...          % Number of light sources
                'viewangle',viewangle);     % view angle
            %             view(-20,10);
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Saving Quiver %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            q = figure(1);
            title('Skyrmion number:', Skyrmion_number)
            quiverfigure = sprintf('dataprocessing/%s/%s/%s/Quiver%s.fig',date,obj,pol,pol);
            savefig(q,quiverfigure,'compact')
            close(q);
            %% Plate Only
            sfigure(2)
            count = count+1;
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Ploting Plate %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            clf();
            h1 = axes;
            axis off
            plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                'abscolmap', ellipses.abscolmap, ...
                'undersamp', 16, ...
                'scale', ellipses.scale, ...
                'back', [1,1,1], ...
                'linewidth', ellipses.linewidth, ...
                'cmap', cm.ellip, 'fill', 1, ...
                'hsv', huecmap, ...
                'quiver', 0, ...
                'stemratio',0.3,...     % Stem length:Arrow length
                'stemwidth', 5, ...     % width of arrow
                'stemlength',2.5,...      % length of arrow
                'zoffset', 0.25,...     % Whenever plot a plate there should be a z offset to remove black points
                'drawplate',1,...       % Draw a plate
                'platepixels',10000000,...  % Number of pixels in a plate default 10201
                'pixelsize',20,...      % Size of each pixel
                'transparency',0.3,...       % Plate transpanrency
                'drawellipse',0,...     % Remove ellipse
                'circularsamp',6,...     % Circular sampling
                'camlight',3,...          % Number of light sources
                'viewangle',viewangle);     % view angle
            %             view(-20,10);
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Saving Plate %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            p = figure(2);
            title('Skyrmion number:', Skyrmion_number)
            platefigure = sprintf('dataprocessing/%s/%s/%s/Plate%s.fig',date,obj,pol,pol);
            savefig(p,platefigure,'compact')
            close(p);
            %% Quiver and Plate
            sfigure(3)
            count = count+1;
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Ploting QandP %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            clf();
            h1 = axes;
            axis off
            plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                'abscolmap', ellipses.abscolmap, ...
                'undersamp', 16, ...
                'scale', ellipses.scale, ...
                'back', [1,1,1], ...
                'linewidth', ellipses.linewidth, ...
                'cmap', cm.ellip, 'fill', 1, ...
                'hsv', huecmap, ...
                'quiver', 1, ...
                'stemratio',0.3,...     % Stem length:Arrow length
                'stemwidth', 5, ...     % width of arrow
                'stemlength',2.5,...      % length of arrow
                'zoffset', 0.25,...
                'drawplate',1,...       % Draw a plate
                'platepixels',10000000,...  % Number of pixels in a plate default 10201
                'pixelsize',20,...      % Size of each pixel
                'transparency',0.3,...       % Plate transpanrency
                'drawellipse',0,...     % Remove ellipse
                'circularsamp',6,...     % Circular sampling
                'camlight',3,...          % Number of light sources
                'viewangle',viewangle);     % view angle
            %             view(-20,10);
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Saving QandP %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            qp = figure(3);
            qandpfigure = sprintf('dataprocessing/%s/%s/%s/QandP%s.fig',date,obj,pol,pol);
            savefig(qp,qandpfigure,'compact')
            close(qp)

            %% Stokes
            sfigure(4)
            title('Skyrmion number:', Skyrmion_number)
            count = count+1;
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Ploting Ellipse %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            clf();
            h1 = axes;
            axis off
            plot_stokes_ellipses_3dquiver(h1, stokes, xx, yy, ...
                'abscolmap', ellipses.abscolmap, ...
                'undersamp', 17, ...
                'scale', ellipses.scale, ...
                'back', [1,1,1], ...
                'linewidth', ellipses.linewidth, ...
                'cmap', cm.ellip, ...
                'fill', 1, ...
                'hsv', huecmap, ...
                'quiver', 0, ...
                'stemratio',0.3,...     % Stem length:Arrow length
                'stemwidth', 5, ...     % width of arrow
                'stemlength',2.5,...      % length of arrow
                'zoffset', 0.25,...
                'drawplate',0,...       % Draw a plate
                'platepixels',500000,...  % Number of pixels in a plate default 10201
                'pixelsize',20,...      % Size of each pixel
                'transparency',0.3,...       % Plate transpanrency
                'drawellipse',1,...     % Remove ellipse
                'circularsamp',6,...     % Circular sampling
                'camlight',3,...          % Number of light sources
                'viewangle',viewangle);     % view angle
            %             view(-20,10);
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Saving Ellipse %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            st = figure(4);
            title('Skyrmion number:', Skyrmion_number)
            qandpfigure = sprintf('dataprocessing/%s/%s/%s/Ellipse%s.fig',date,obj,pol,pol);
            savefig(st,qandpfigure)
            close(st)


            %% 3D plot & scaling by RC/LC
            sfigure(5)
            title('Skyrmion number:', Skyrmion_number)
            count = count+1;
            waitbar(count/(nobj *npol*5),f,sprintf('Step %d/%d: Ploting XY quiver %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            clf();
            h1 = axes;
            axis off

            h1 = subplot(1, 2, 1);
            plot_stokes_ellipses(h1, stokes, xx, yy, ...
                'abscolmap', ellipses.abscolmap, ...
                'undersamp', 32, ...
                'scale', ellipses.scale, ...
                'back', ellipses.back, ...
                'linewidth', ellipses.linewidth, ...
                'cmap', cm.ellip, 'fill', 1, ...
                'hsv', 0, ...
                'quiver', 1, ...
                'scalebyz', 10, ...
                'zoffset', 1);
            view(-20, 10);
            h1 = subplot(1, 2, 2);
            plot_stokes_ellipses(h1, stokes, xx, yy, ...
                'abscolmap', ellipses.abscolmap, ...
                'undersamp', 32, ...
                'scale', ellipses.scale, ...
                'back', ellipses.back, ...
                'linewidth', ellipses.linewidth, ...
                'cmap', cm.ellip, 'fill', 1, ...
                'hsv', 1, ...
                'quiver', 1, ...
                'scalebyz',10, ...
                'zoffset', 1);
            view(-20, 10);
            waitbar(count/(nobj*sum(ncopy)*5),f,sprintf('Step %d/%d: Saving XY quiver %s ... Time elapsed: %d sec',count,nobj *npol*5,pol,floor(toc)))
            xy = figure(5);
            title('Skyrmion number:', Skyrmion_number)
            XYquiverfigure = sprintf('dataprocessing/%s/%s/%s/XYquiver%s.fig',date,obj,pol,pol);
            savefig(xy,XYquiverfigure)
            close(xy)
        end
    end
end
close(f);
toc

