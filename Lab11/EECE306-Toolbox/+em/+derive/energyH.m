function W = energyH(G,A,mur)
%ENERGYH Magnetic energy per unit length on a two-dimensional grid.
%   W = em.derive.energyH(G,A,mur) integrates |B|^2/(2*mu0*mur)
%   over the cross-section represented by G. A contains |B| at
%   the grid nodes. mur may be a positive scalar or a grid-sized array.

if nargin < 3 || isempty(mur), mur = 1; end
if ~isstruct(G) || ~isfield(G,'X') || ~isfield(G,'Y') || ...
        ~isfield(G,'hx') || ~isfield(G,'hy')
    error('em.derive.energyH:InvalidGrid', ...
        'G must contain X, Y, hx, and hy fields from em.solve.grid2d.');
end
if ~isequal(size(A),size(G.X)) || any(~isfinite(A(:))) || any(A(:)<0)
    error('em.derive.energyH:InvalidField', ...
        'A must be a finite, nonnegative array matching the grid.');
end
if isscalar(mur)
    M = repmat(mur,size(G.X));
else
    M = mur;
end
if ~isequal(size(M),size(G.X)) || any(~isfinite(M(:))) || any(M(:)<=0)
    error('em.derive.energyH:InvalidPermeability', ...
        'mur must be positive, finite, and scalar or grid-sized.');
end

% Tensor-product trapezoidal quadrature on the grid nodes.
[Ny,Nx] = size(G.X);
wx = G.hx*ones(1,Nx);
wy = G.hy*ones(Ny,1);
wx([1 end]) = G.hx/2;
wy([1 end]) = G.hy/2;
mu0 = em.const.mu0();
W = sum(sum((A.^2 ./ (2*mu0.*M)) .* (wy*wx)));
end
