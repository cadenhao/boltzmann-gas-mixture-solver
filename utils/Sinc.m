function y = Sinc(x)
% SINC  Unnormalized sinc function: sin(x)/x, with Sinc(0) = 1.
%
%   y = Sinc(x) computes the unnormalized sinc function element-wise.
%   At x == 0 the limiting value 1 is returned.

y = ones(size(x));
nz = (x ~= 0);
y(nz) = sin(x(nz)) ./ x(nz);
end
