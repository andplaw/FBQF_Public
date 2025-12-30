function w = EC_weights(al,h,z)
% Calculate weights in a stencil matching the Taylor expansion
% ζ(α+1)/0!+ζ(α)(hξ)/1!+ζ(α-1)(hξ)2/2!+ζ(α-2)(hξ)3/3!+ζ(α-3)(hξ)4/4!+...
% Input parameters
% al The parameter denoted α above
% h Step size in TR-type approximation (with first term omitted)
% z Stencil node locations (array or vector)
% Output parameter
% w Weights at locations given by z
dm = size(z); % Dimensions of z; to use in reshape for w
z = z(:); sq = (0:length(z)-1); % Make z a column vector
rhs = zeta(al+1-sq).*h.^sq; % Get RHS vector for weight calculation
A = rot90(vander(z)); % vandermonde coefficient matrix
w = A\rhs'; % Solve linear system
w = reshape(w,dm); % Arrange weights in same way used for z
end