function fL_polar = cart2polar(fL, params)
% CART2POLAR  Interpolate a distribution from the Cartesian grid to
%             the polar grid using 'makima' interpolation.
%
%   fL_polar = cart2polar(fL, params) takes the Nv x Nv Cartesian-grid
%   values fL and returns Nr x Nsigma values on the polar grid.
%
%   The Cartesian domain [-Lv, Lv]^2 is first zero-padded to [-2Lv, 2Lv]^2
%   so that the circumscribing disk of radius sqrt(2)*Lv is contained.

r     = params.r;
sigma = params.sigma;
Nv    = params.Nv;
Lv    = params.Lv;

% Zero-pad fL onto a doubled domain to cover the full circumscribing disk
fL_extended = zeros(2*Nv, 2*Nv);
fL_extended(Nv/2+1 : 3*Nv/2, Nv/2+1 : 3*Nv/2) = fL;

Nv_ext = 2 * Nv;
[v1_ext, v2_ext] = ndgrid(4*Lv/Nv_ext * (-Nv_ext/2 : Nv_ext/2-1));

% Cartesian coordinates of polar grid points
v1_polar = r .* cos(sigma.');
v2_polar = r .* sin(sigma.');

fL_polar = interpn(v1_ext, v2_ext, fL_extended, v1_polar, v2_polar, 'makima');
end
