function Q = polar2cart(Q_polar, params)
% POLAR2CART  Interpolate values from the polar grid back to the
%             Cartesian grid using 'makima' interpolation.
%
%   Q = polar2cart(Q_polar, params) takes Nr x Nsigma polar-grid values
%   and returns Nv x Nv Cartesian-grid values.

Q = interpn(params.r_grid, params.sigma_grid, Q_polar, ...
            params.radii, params.angles, 'makima');
end
