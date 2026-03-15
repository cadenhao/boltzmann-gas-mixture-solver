function M = Maxwellian(rho, u, theta, params)
% MAXWELLIAN  Evaluate a 2D Maxwellian distribution on the velocity grid.
%
%   M = Maxwellian(rho, u, theta, params) returns the Maxwellian
%       M(v) = rho / (2*pi*theta) * exp( -|v - u|^2 / (2*theta) )
%   evaluated on the velocity grid defined in params.
%
%   Inputs:
%       rho    - Number density (scalar).
%       u      - Mean velocity [u1, u2] (1x2 vector).
%       theta  - Temperature (scalar).
%       params - Parameter struct containing v1, v2 velocity grids.
%
%   Output:
%       M      - Nv x Nv array of Maxwellian values.

v1 = params.v1;
v2 = params.v2;

M = rho ./ (2*pi*theta) .* exp(-((u(1) - v1).^2 + (u(2) - v2).^2) ./ (2*theta));
end
