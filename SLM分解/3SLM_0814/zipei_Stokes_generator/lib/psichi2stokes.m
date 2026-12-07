
function [stokes] = psichi2stokes(psi, chi)

% 0 <= 2*psi < 2*pi
% -pi/2 <= 2*chi < pi/2

assert(size(psi, 1) == 1);
assert(size(chi, 1) == 1);
stokes = [
        cos(2*chi).*cos(2*psi);
        cos(2*chi).*sin(2*psi);
        sin(2*chi);
        ];
end
