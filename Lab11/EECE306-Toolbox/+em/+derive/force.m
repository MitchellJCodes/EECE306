function F = force(s1,s2)
%FORCE Force on source s2 due to the field produced by source s1.
%   F = em.derive.force(s1,s2) supports two charge sources or two
%   current sources. A mixed charge/current pair is not supported.
%
%   For current sources, dF_i = Idl_i x B_1(r_i).
%   For charge sources, dF_i = q_i*w_i*E_1(r_i).

validateSource(s1);
validateSource(s2);
if ~strcmp(s1.type,s2.type)
    error('em.derive.force:MixedTypes', ...
        'Force requires two charge sources or two current sources; received %s and %s.', ...
        s1.type,s2.type);
end

n2 = size(s2.pos,1);
F = zeros(1,3);
if n2 == 0
    return
end

% Keep the temporary observation-by-source arrays bounded for large
% discretizations such as the 4000-element parallel-wire test.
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
        qweight = s2.q(idx).*s2.w(idx);
        dF = E.*qweight(:);
    end
    F = F + sum(dF,1);
end
end

function validateSource(s)
if ~isstruct(s) || ~isfield(s,'type') || ~isfield(s,'pos') || ...
        ~isfield(s,'w') || size(s.pos,2) ~= 3 || ...
        numel(s.w) ~= size(s.pos,1) || any(~isfinite(s.pos(:))) || ...
        any(~isfinite(s.w(:)))
    error('em.derive.force:InvalidSource', ...
        'Each source must contain finite M-by-3 positions and M weights.');
end
if strcmp(s.type,'current')
    if ~isfield(s,'Idl') || ~isequal(size(s.Idl),size(s.pos)) || ...
            any(~isfinite(s.Idl(:)))
        error('em.derive.force:InvalidCurrentSource', ...
            'A current source must contain finite M-by-3 Idl values.');
    end
elseif strcmp(s.type,'charge')
    if ~isfield(s,'q') || numel(s.q) ~= size(s.pos,1) || ...
            any(~isfinite(s.q(:)))
        error('em.derive.force:InvalidChargeSource', ...
            'A charge source must contain one finite charge density per element.');
    end
else
    error('em.derive.force:InvalidType', ...
        'Source type must be ''charge'' or ''current''.');
end
end
