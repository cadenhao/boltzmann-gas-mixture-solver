function err = relative_error(f_fine, f_coarse, norm_type, epsilon, dt, t_final)
% RELATIVE_ERROR  Compute the relative error between solutions on two grids.
%
%   err = relative_error(f_fine, f_coarse, norm_type, epsilon, dt, t_final)
%   interpolates the finer-grid solution onto the coarser grid and computes
%   the relative error in the specified norm.
%
%   Inputs:
%       f_fine    - Solution on the fine grid (Nv_fine x Nv_fine).
%       f_coarse  - Solution on the coarse grid (Nv_coarse x Nv_coarse).
%       norm_type - 'L1' or 'L2'.
%       epsilon   - Mass ratio parameter (for grid construction).
%       dt        - Time step (for grid construction).
%       t_final   - Final time (for grid construction).
%
%   Output:
%       err       - Scalar relative error.

Nv_coarse = size(f_coarse, 1);
Nv_fine   = size(f_fine, 1);

params_coarse = parameters(epsilon, Nv_coarse, dt, t_final);
params_fine   = parameters(epsilon, Nv_fine,   dt, t_final);

v1_fine   = params_fine.v1;
v2_fine   = params_fine.v2;
v1_coarse = params_coarse.v1;
v2_coarse = params_coarse.v2;
v_fine    = params_fine.v;
v_coarse  = params_coarse.v;

% Interpolate fine-grid solution onto the coarse grid
f_fine_interp = interpn(v1_fine, v2_fine, f_fine, ...
                        v1_coarse, v2_coarse, 'spline');

if strcmpi(norm_type, 'L1')
    err = trapz(v_coarse, trapz(v_coarse, abs(f_coarse - f_fine_interp), 1), 2) ...
        / trapz(v_fine, trapz(v_fine, abs(f_fine), 1), 2);
elseif strcmpi(norm_type, 'L2')
    err = sqrt(trapz(v_coarse, trapz(v_coarse, (f_coarse - f_fine_interp).^2, 1), 2)) ...
        / sqrt(trapz(v_fine, trapz(v_fine, f_fine.^2, 1), 2));
else
    error('Unsupported norm type: %s. Use ''L1'' or ''L2''.', norm_type);
end
end
