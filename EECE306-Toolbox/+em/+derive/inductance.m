function L = inductance(s,opts)
%INDUCTANCE Estimate self inductance in H by integrating magnetic energy.
%   L=EM.DERIVE.INDUCTANCE(S,OPTS) computes 2W/I^2 using midpoint volume
%   quadrature and B in vacuum. box (default 5 m) is the half-width about
%   the source bounding-box center. N (default 60) is samples per axis.
%   Scalars give a cube; optional 1x3 box and N permit rectangular grids.
%   I (default 1 A) must match the excitation and be nonzero. Resolve the
%   source sheet and check box/grid refinement separately.
%   Ideal filament self inductance diverges. A merged source retains only
%   a generic label, so callers must ensure it represents a current sheet.
if nargin<2 || isempty(opts), opts=struct(); end
validateattributes(opts,{'struct'},{'scalar'},mfilename,'opts');
if ~isfield(opts,'box'), opts.box=5; end
if ~isfield(opts,'N'), opts.N=60; end
if ~isfield(opts,'I'), opts.I=1; end
validateattributes(opts.box,{'numeric'},{'row','real','finite','positive'},mfilename,'opts.box');
validateattributes(opts.N,{'numeric'},{'row','real','finite','integer','positive'},mfilename,'opts.N');
validateattributes(opts.I,{'numeric'},{'scalar','real','finite','nonzero'},mfilename,'opts.I');
if ~ismember(numel(opts.box),[1 3]) || ~ismember(numel(opts.N),[1 3])
    error('em:derive:inductance:Grid','opts.box and opts.N must be scalar or 1x3.');
end
if ~isstruct(s) || ~isscalar(s) || ~isfield(s,'type') || ~strcmp(s.type,'current') || ~isfield(s,'pos')
    error('em:derive:inductance:Source','s must be a current source struct.');
end
if isfield(s,'label') && strcmp(s.label,'filament current')
    error('em:derive:inductance:Filament','Ideal filament self inductance diverges. Use a current sheet.');
end
validateattributes(s.pos,{'numeric'},{'ncols',3,'2d','nonempty','real','finite'},mfilename,'s.pos');
box = double(opts.box).*ones(1,3);
n = double(opts.N).*ones(1,3);
lo = min(s.pos,[],1); hi = max(s.pos,[],1);
center = (lo+hi)/2;
if any((hi-lo)/2 >= box)
    error('em:derive:inductance:Box','opts.box must enclose the source elements.');
end
step = 2*box./n;
x = center(1)-box(1)+((1:n(1))-.5)*step(1);
y = center(2)-box(2)+((1:n(2))-.5)*step(2);
z = center(3)-box(3)+((1:n(3))-.5)*step(3);
[X,Y] = ndgrid(x,y);
xy = [X(:),Y(:)];
b2 = 0;
for zi = z
    B = em.field.B(s,[xy,repmat(zi,size(xy,1),1)]);
    b2 = b2+sum(B(:).^2);
end
L = b2*prod(step)/(em.const.mu0()*double(opts.I)^2);
end
