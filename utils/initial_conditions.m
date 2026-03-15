function [fL_init, fH_init] = initial_conditions(params)
% INITIAL_CONDITIONS  Generate bi-modal Maxwellian initial data for the
%                     light and heavy species.
%
%   [fL_init, fH_init] = initial_conditions(params) returns initial
%   distribution functions on the Nv x Nv velocity grid.
%
%   The light species is initialized as a superposition of two Maxwellians
%   with opposing bulk velocities.  The heavy species uses a similar
%   bi-modal setup with different parameters.

fL_init = 0.5 * Maxwellian(1,  1.2*[1,0], 1,   params) ...
        + 0.5 * Maxwellian(1, -0.5*[1,0], 1,   params);

fH_init = 0.5 * Maxwellian(1, -1.2*[1,0], 0.5, params) ...
        + 0.5 * Maxwellian(1,  0.5*[1,0], 0.5, params);
end
