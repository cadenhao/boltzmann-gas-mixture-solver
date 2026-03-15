function [Q, Q_minus] = Boltzmann(f, g, params)
% BOLTZMANN  Evaluate the intra-particle collision operator Q(f, g) on CPU.
%
%   [Q, Q_minus] = Boltzmann(f, g, params) computes the Boltzmann collision
%   operator using the Mouhot-Pareschi fast Fourier spectral method for
%   Maxwell molecules in 2D.
%
%   Inputs:
%       f, g   - Nv x Nv distribution functions on the velocity grid.
%       params - Parameter struct (uses l1, l2, M1v, R1v, BLL).
%
%   Outputs:
%       Q       - Nv x Nv collision operator Q(f, g).
%       Q_minus - Nv x Nv loss term of the collision operator.

l1 = params.l1;
l2 = params.l2;
Mv = params.M1v;
Rv = params.R1v;
B  = params.BLL;

% Angular discretization of the half-sphere S^1
theta   = reshape((0.5*pi/Mv : pi/Mv : pi - 0.5*pi/Mv), 1, 1, Mv);
w_theta = pi / Mv;

% Kernel modes (Fourier-space weights)
alpha  = 2*Rv .* Sinc(Rv*l1.*cos(theta) + Rv*l2.*sin(theta));
alpha_ = 2*Rv .* Sinc(Rv*sqrt(l1.^2 + l2.^2 - (l1.*cos(theta) + l2.*sin(theta)).^2));

% Gain and loss terms via FFT convolution
Q       = w_theta * 2*B .* real(sum( ...
              ifft2(alpha .* fft2(f)) .* ifft2(alpha_ .* fft2(g)) ...
            - f .* ifft2(fft2(g) .* alpha .* alpha_), 3));
Q_minus = w_theta * 2*B .* real(sum(ifft2(fft2(g) .* alpha .* alpha_), 3));
end
