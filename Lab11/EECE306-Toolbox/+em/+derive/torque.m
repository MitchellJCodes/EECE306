function T = torque(s1,s2,rc)
%TORQUE Torque on source s2 due to source s1, about reference point rc.
%   T = em.derive.torque(s1,s2,rc) sums (r_i-rc) x dF_i over
%   the elements of s2. Charge and current source pairs are supported.

if nargin < 3 || numel(rc) ~= 3 || any(~isfinite(rc(:)))
    error('em.derive.torque:InvalidReference', ...
        'rc must be a finite three-component reference point.');
end
rc = reshape(rc,1,3);
validateTorqueSource(s1);
validateTorqueSource(s2);
if ~strcmp(s1.type,s2.type)
    error('em.derive.torque:MixedTypes', ...
        'Torque requires two charge sources or two current sources.');
end

n2 = size(s2.pos,1);
T = zeros(1,3);
blockSize = 128;
for first = 1:blockSize:n2
    last = min(n2,first+blockSize-1);
    idx = first:last;
    r = s2.pos(idx,:);
    if strcmp(s1.type,'current')
        B = em.field.B(s1,r);
        dF = cross(s2.Idl(idx,:),B,2);
    else
        E = em.field.E(s1,r);
        dF = E.*(s2.q(idx).*s2.w(idx));
    end
    momentArm = r - rc;
    T = T + sum(cross(momentArm,dF,2),1);
end
end

function validateTorqueSource(s)
if ~isstruct(s) || ~isfield(s,'type') || ~isfield(s,'pos') || ...
        ~isfield(s,'w') || size(s.pos,2) ~= 3 || ...
        numel(s.w) ~= size(s.pos,1)
    error('em.derive.torque:InvalidSource', ...
        'Each source must contain positions and element weights.');
end
if strcmp(s.type,'current')
    if ~isfield(s,'Idl') || ~isequal(size(s.Idl),size(s.pos))
        error('em.derive.torque:InvalidSource', ...
            'Current sources must contain an M-by-3 Idl array.');
    end
elseif strcmp(s.type,'charge')
    if ~isfield(s,'q') || numel(s.q) ~= size(s.pos,1)
        error('em.derive.torque:InvalidSource', ...
            'Charge sources must contain one charge density per element.');
    end
else
    error('em.derive.torque:InvalidType','Unknown source type.');
end
end
