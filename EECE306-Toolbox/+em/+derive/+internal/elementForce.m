function f = elementForce(s1,s2)
% Force on each element of s2 from s1.
for s = {s1,s2}
    t = s{1};
    if ~isstruct(t) || ~isscalar(t) || ~isfield(t,'type') || ...
            ~any(strcmp(t.type,{'charge','current'})) || ~isfield(t,'pos')
        error('em:derive:InvalidSource','s1 and s2 must be source structs.');
    end
end
if ~strcmp(s1.type,s2.type)
    error('em:derive:MixedSources','s1 and s2 must both be charge or both be current sources.');
end
if ~isnumeric(s2.pos) || ~isreal(s2.pos) || ~ismatrix(s2.pos) || ...
        size(s2.pos,2)~=3 || any(~isfinite(s2.pos(:)))
    error('em:derive:InvalidPosition','s2.pos must be finite real Mx3.');
end
m = size(s2.pos,1);
if strcmp(s2.type,'charge')
    for name = {'q','w'}
        key = name{1};
        if ~isfield(s2,key) || ~isnumeric(s2.(key)) || ~isreal(s2.(key)) || ...
                numel(s2.(key))~=m || any(~isfinite(reshape(s2.(key),[],1)))
            error('em:derive:InvalidCharge','s2.%s must contain M finite real values.',key);
        end
    end
    f = em.field.E(s1,s2.pos).*(s2.q(:).*s2.w(:));
else
    if ~isfield(s2,'Idl') || ~isnumeric(s2.Idl) || ~isreal(s2.Idl) || ...
            ~isequal(size(s2.Idl),[m 3]) || any(~isfinite(s2.Idl(:)))
        error('em:derive:InvalidCurrent','s2.Idl must be finite real Mx3.');
    end
    f = cross(s2.Idl,em.field.B(s1,s2.pos),2);
end
end
