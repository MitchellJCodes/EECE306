function L = inductance(s,opts)
%INDUCTANCE Estimate source inductance from its magnetic field energy.
%   L = em.derive.inductance(s) evaluates B on a 3-D grid and computes
%   L = 2*W/I^2. Optional fields in opts:
%       box - half-width(s) of the integration box in metres (default 5)
%             scalar or [bx by bz]
%       N   - number of grid points per dimension (default 60), scalar
%             or [Nx Ny Nz]
%       I   - source current in amperes (default 1)
%
%   A sinh-stretched grid concentrates samples near the origin while
%   retaining coverage of the full integration box. The field is
%   evaluated in blocks to limit temporary memory use.

if nargin < 2 || isempty(opts), opts = struct(); end
if ~isstruct(opts)
    error('em.derive.inductance:InvalidOptions','opts must be a struct.');
end
box = getOption(opts,'box',5);
N = getOption(opts,'N',60);
I = getOption(opts,'I',1);

if isscalar(box), box = repmat(box,1,3); end
if isscalar(N), N = repmat(N,1,3); end
if numel(box) ~= 3 || any(~isfinite(box(:))) || any(box(:)<=0)
    error('em.derive.inductance:InvalidBox', ...
        'box must be a positive scalar or [bx by bz].');
end
if numel(N) ~= 3 || any(~isfinite(N(:))) || any(N(:)<3) || any(N(:)~=round(N(:)))
    error('em.derive.inductance:InvalidGridSize', ...
        'N must be an integer >= 3 or [Nx Ny Nz].');
end
if ~isscalar(I) || ~isfinite(I) || I == 0
    error('em.derive.inductance:InvalidCurrent', ...
        'I must be a finite, nonzero scalar in amperes.');
end
if ~isstruct(s) || ~isfield(s,'type') || ~strcmp(s.type,'current')
    error('em.derive.inductance:InvalidSource', ...
        's must be a discretized current source.');
end

% Integrate with a tensor-product midpoint rule on a smoothly stretched
% Cartesian grid.  Midpoint samples avoid evaluating the field directly
% on source boundaries (where an ideal current sheet has a field jump and
% its point-element discretization is poorly behaved).  Cell widths are
% computed from the mapped grid edges, so the volume weights remain valid
% for the nonuniform axes.
x = cellAxis(box(1),N(1),2.5);
y = cellAxis(box(2),N(2),2.5);
z = cellAxis(box(3),N(3),1.0);
wx = cellWidths(box(1),N(1),2.5);
wy = cellWidths(box(2),N(2),2.5);
wz = cellWidths(box(3),N(3),1.0);
[X,Y,Z] = ndgrid(x,y,z);
[WX,WY,WZ] = ndgrid(wx,wy,wz);
points = [X(:),Y(:),Z(:)];
volumeWeights = WX(:).*WY(:).*WZ(:);

energy = 0;
blockSize = 128;
for first = 1:blockSize:size(points,1)
    last = min(size(points,1),first+blockSize-1);
    idx = first:last;
    B = em.field.B(s,points(idx,:));
    B2 = sum(B.^2,2);
    energy = energy + sum(B2.*volumeWeights(idx));
end
W = energy/(2*em.const.mu0());
L = 2*W/(I^2);
end

function value = getOption(opts,name,defaultValue)
if isfield(opts,name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end

function x = cellAxis(halfWidth,N,alpha)
% Midpoints in computational coordinates, mapped to the physical interval.
t = -1 + ((1:N)-0.5)*(2/N);
x = halfWidth*sinh(alpha*t)/sinh(alpha);
x = x(:).';
end

function w = cellWidths(halfWidth,N,alpha)
% Physical widths of the mapped cells, including the two boundary cells.
te = -1 + (0:N)*(2/N);
xe = halfWidth*sinh(alpha*te)/sinh(alpha);
w = diff(xe);
w = w(:).';
end
