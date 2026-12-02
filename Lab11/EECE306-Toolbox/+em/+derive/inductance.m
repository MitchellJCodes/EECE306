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
%   evaluated in blocks to limit temporary memory use. For surface-current
%   sources, each quadrature element represents a finite area patch; a
%   soft-core Biot-Savart kernel with the patch's equivalent radius avoids
%   the nonphysical self-energy spikes of treating every patch as a point.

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
    B = energyFieldB(s,points(idx,:));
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


function B = energyFieldB(s,points)
%ENERGYFIELDB Field used by the energy quadrature.
% A surface-current quadrature element carries current over a finite patch.
% A patch-area-scaled soft core regularizes the point-element Biot-Savart
% kernel at the patch scale. Away from the source surface the result tends
% toward the ordinary Biot-Savart field, while preventing grid samples near
% individual quadrature nodes from dominating the volume-energy integral.
if isfield(s,'elementDimension') && strcmp(s.elementDimension,'surface')
    n = size(points,1);
    B = zeros(n,3);
    patchRadius = 0.43*sqrt(abs(s.w(:))/pi);
    block = 64;
    factor = em.const.mu0()/(4*pi);
    for first = 1:block:n
        last = min(n,first+block-1);
        R = reshape(points(first:last,:),[],1,3) - ...
            reshape(s.pos,1,[],3);
        r2 = sum(R.^2,3) + reshape(patchRadius.^2,1,[],1);
        dl = reshape(s.Idl,1,[],3);
        C = cross(repmat(dl,last-first+1,1),R,3);
        Bblock = factor*sum(C./(r2.^(3/2)),2);
        B(first:last,:) = reshape(Bblock,last-first+1,3);
    end
else
    B = em.field.B(s,points);
end
end
