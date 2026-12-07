%% colormaps


cm = struct();
cm.int = load_mycmap('cmaps/MyColormaps.mat');
cm.phase = load_mycmap('cmaps/MyColormaps.mat');
% cm.ellip = load_mycmap('cmaps/MyColormaps1.mat');
cm.ellip = jet();
cm.stokes = load_mycmap('cmaps/MyColormaps3.mat');
cm.psf = parula();
cm.mueller = parula();

% cm = struct();
% cm.int = jet();
% cm.phase = jet();
% cm.ellip = parula();
% cm.stokes = parula();
% cm.psf = parula();
% cm.mueller = jet();

ellipses = struct();
ellipses.sampling = 24;
ellipses.scale = 1;
ellipses.abscolmap = 1;
ellipses.linewidth = 1;
ellipses.back = [0, 0, 0];

