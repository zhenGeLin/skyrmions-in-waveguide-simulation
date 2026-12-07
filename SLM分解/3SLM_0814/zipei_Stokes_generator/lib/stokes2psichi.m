
function [psi, chi] = stokes2psichi(stokes)

% 0 <= 2*psi < 2*pi
% -pi/2 <= 2*chi < pi/2
% stokes = [
%         cos(2*chi).*cos(2*psi);
%         cos(2*chi).*sin(2*psi);
%         sin(2*chi);
%         ];

assert(size(stokes, 1) == 3);
psi = atan2(stokes(2, :), stokes(1, :));
psi(psi < 0) = psi(psi < 0) + 2*pi;
psi = psi/2;

chi = asin(stokes(3, :))/2;

map = isfinite(psi(:));
assert(min(2*psi(map)) >= 0);
assert(max(2*psi(map)) <= 2*pi);
assert(min(2*chi(map)) >= -pi/2);
assert(max(2*chi(map)) <= pi/2);

stokes2 = psichi2stokes(psi, chi);
map1 = isfinite(stokes);
err = abs(stokes - stokes2);
err = err(map1(:));
% fprintf('max(err(:)) %g\n', max(err(:)));
% allclose(stokes(map1), stokes2(map1));
% assignin('base','stokes',stokes)
% assignin('base','stokes2',stokes2)
assert(max(err) < 1e-7);


